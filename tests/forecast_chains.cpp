// Small, deterministic cold chains around the archived joint state, in BAT's tree format.
#include "goldenmodesB_indSU3.h"
#include <BAT/BCGaussianPrior.h>
#include <TFile.h>
#include <TTree.h>
#include <mpi.h>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace {
void writeChain(const std::map<std::string, double>& state, const std::string& sector, bool oldPrior = false)
{
    const bool ideal = sector == "PVD";
    double ewp = .03;
    goldenmodesB_indSU3 model(ewp, ideal || sector == "P", ideal || sector == "V", ideal || sector == "D", .3, true,
                              false, false, false, false, false, false, false, false, false, false,
                              true, goldenmodesB_indSU3::CMSInputs::PAS, false);
    model.SetSU3Weight("abs");
    if (ideal)
        model.FixPureSubleading();
    if (oldPrior)
        model.GetParameter("myphis").SetPrior(std::make_shared<BCGaussianPrior>(-.037, .006));

    std::string path = oldPrior ? "oldD.root" : sector + ".root";
    TFile file(path.c_str(), "RECREATE");
    TTree tree("model_mcmc", "model_mcmc");
    unsigned chain, iteration;
    int phase = 1;
    double ll, prior, probability;
    tree.Branch("Chain", &chain, "Chain/i");
    tree.Branch("Iteration", &iteration, "Iteration/i");
    tree.Branch("Phase", &phase, "Phase/I");
    tree.Branch("LogLikelihood", &ll, "LogLikelihood/D");
    tree.Branch("LogProbability", &probability, "LogProbability/D");
    // Exercise the LogProbability - LogLikelihood fallback as well.
    if (sector != "V") tree.Branch("LogPrior", &prior, "LogPrior/D");
    std::vector<double> p(model.GetNParameters());
    for (unsigned i = 0; i < p.size(); ++i)
        tree.Branch(model.GetParameter(i).GetSafeName().c_str(), &p[i],
                    (model.GetParameter(i).GetSafeName() + "/D").c_str());

    // The ideal scan has a unique median at iteration 13. Only the two
    // mixing phases vary, so roundoff in CP magnitudes must not affect it.
    for (iteration = 1; iteration <= (ideal ? 25u : 5u); ++iteration) {
        for (unsigned i = 0; i < p.size(); ++i) {
            const auto& par = model.GetParameter(i);
            const auto& name = par.GetName();
            p[i] = ideal && par.Fixed() ? par.GetFixedValue() : state.at(name);
            if (name == "myphid" || name == "myphis")
                p[i] += ideal ? (int(iteration) - 13) * .001 :
                        iteration == 1 ? -.001 : iteration == 5 ? .001 : 0.;
        }
        ll = model.LogLikelihood(p);
        prior = model.LogAPrioriProbability(p);
        probability = ll + prior;
        for (chain = 0; chain < 4; ++chain) tree.Fill();
    }
    tree.Write();
}
}

int main(int argc, char** argv)
{
    if (argc != 2) return 1;
    MPI_Init(&argc, &argv);
    int status = 0;
    try {
        std::ifstream input(argv[1]);
        std::map<std::string, double> state;
        std::string name;
        double value;
        while (input >> name >> value) state.emplace(name, value);
        for (const auto* sector : {"P", "V", "D", "PVD"}) writeChain(state, sector);
        writeChain(state, "D", true);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        status = 1;
    }
    MPI_Finalize();
    return status;
}
