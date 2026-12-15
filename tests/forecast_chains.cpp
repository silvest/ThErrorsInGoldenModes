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
void writeChain(const std::map<std::string, double>& state, char sector, bool oldPrior = false)
{
    double ewp = .03;
    goldenmodesB_indSU3 model(ewp, sector == 'P', sector == 'V', sector == 'D', .3, true,
                              false, false, false, false, false, false, false, false, false, false,
                              true, goldenmodesB_indSU3::CMSInputs::PAS, false);
    model.SetSU3Weight("abs");
    if (oldPrior)
        model.GetParameter("myphis").SetPrior(std::make_shared<BCGaussianPrior>(-.037, .006));

    std::string path = oldPrior ? "oldD.root" : std::string(1, sector) + ".root";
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
    if (sector != 'V') tree.Branch("LogPrior", &prior, "LogPrior/D");
    std::vector<double> p(model.GetNParameters());
    for (unsigned i = 0; i < p.size(); ++i)
        tree.Branch(model.GetParameter(i).GetSafeName().c_str(), &p[i],
                    (model.GetParameter(i).GetSafeName() + "/D").c_str());

    // Three central samples pin the marginal medians. The two offsets provide
    // nonzero interval widths for the reference selection in each sector.
    for (iteration = 1; iteration <= 5; ++iteration) {
        for (unsigned i = 0; i < p.size(); ++i) {
            const auto& name = model.GetParameter(i).GetName();
            p[i] = state.at(name);
            if (name == "myphid" || name == "myphis")
                p[i] += iteration == 1 ? -.001 : iteration == 5 ? .001 : 0.;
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
        for (char sector : {'P', 'V', 'D'}) writeChain(state, sector);
        writeChain(state, 'D', true);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        status = 1;
    }
    MPI_Finalize();
    return status;
}
