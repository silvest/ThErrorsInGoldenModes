#include "goldenmodesB.h"
#include "goldenmodesB_indSU3.h"
#include <mpi.h>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <type_traits>

template<class Model> class Inspect : public Model {
public:
    using Model::Model;
    void verify(bool constraint) {
        std::vector<double> p;
        for(unsigned i=0;i<this->GetNParameters();++i) {
            const auto& par=this->GetParameter(i);
            p.push_back(par.Fixed()?par.GetFixedValue():par.GetLowerLimit()+(.41+.031*(i%5))*par.GetRangeWidth());
        }
        const double original=this->LogLikelihood(p);
        this->SetWriteMCMCWeights();
        const double captured=this->EvaluateOutputLikelihood(p);
        if(!std::isfinite(original) || captured!=original)throw std::runtime_error("weight capture changed model likelihood");
        double sum=0.;unsigned groups=0,singles=0,members=0,constraints=0;
        for(const auto& item:this->likelihoodWeights.Entries()) {
            const auto& e=item.second;
            if(!e.active || !std::isfinite(e.value))throw std::runtime_error("invalid captured term");
            if(e.additive)sum+=e.value;
            groups+=e.kind=="correlated_block";singles+=e.kind=="uncorrelated";
            members+=e.kind=="correlated_member";constraints+=e.kind=="constraint";
        }
        if(std::abs(sum-original)>1.e-10*std::max(1.,std::abs(original)) || !groups || !singles || members<groups || constraints!=unsigned(constraint))
            throw std::runtime_error("missing or incorrectly classified model likelihood terms");
        std::cout<<"PASS: "<<groups<<" blocks, "<<singles<<" singles, "<<members<<" member contrasts, "<<constraints<<" constraints\n";
    }
};
template<class Model> class InspectPhase : public Model {
public:
    using Model::Model;

    void verifyPhaseCharts()
    {
        constexpr double pi = std::numbers::pi;
        const auto close = [](double actual, double expected, double tolerance, const char* message) {
            if (!std::isfinite(actual) || std::abs(actual - expected) > tolerance)
                throw std::runtime_error(message);
        };

        // Initialise the model parameters before injecting individual predictions.
        std::vector<double> parameters;
        for (unsigned i = 0; i < this->GetNParameters(); ++i) {
            const auto& par = this->GetParameter(i);
            parameters.push_back(par.Fixed() ? par.GetFixedValue()
                                            : par.GetLowerLimit() + (.41 + .031*(i%5))*par.GetRangeWidth());
        }
        this->LogLikelihood(parameters);

        // Hold the other five LHCb coordinates at their published centers,
        // and go through the same model likelihood and capture paths as a fit.
        auto& obs = this->obs;
        this->channels = {"Bsjpsiphi"};
        obs = {{"phis_Bsjpsiphi", -0.044}, {"lambda_Bsjpsiphi", 0.990},
               {"f_perp_Bsjpsiphi", 0.2471}, {"f_0_Bsjpsiphi", 0.5175},
               {"f_paral_Bsjpsiphi", 1. - 0.2471 - 0.5175},
               {"delta_perp_Bsjpsiphi", 2.924}};
        std::map<std::string, std::pair<TComplex, TComplex>> amplitudes;
        this->SetWriteMCMCWeights();
        const auto weight = [&](double phase) {
            obs["delta_paral_Bsjpsiphi"] = phase;
            const double ordinary = this->Calculate_CorrelatedObservables(amplitudes);
            {
                LikelihoodWeightOutput::Capture capture(this->likelihoodWeights);
                close(this->Calculate_CorrelatedObservables(amplitudes), ordinary, 1.e-12,
                      "phase lift changed the likelihood when capturing weights");
            }
            close(obs.at("delta_paral_Bsjpsiphi"), phase, 0.,
                  "phase lift changed the saved observable");
            for (const auto& item : this->likelihoodWeights.Entries()) {
                const auto& e = item.second;
                if (e.active && e.kind == "correlated_block" && e.name == "Bsjpsiphi_LHCb2023sim")
                    return e.value;
            }
            throw std::runtime_error("LHCb phase block missing from captured weights");
        };
        close(weight(3.150 - 2.*pi), 0., 1.e-12, "wrapped LHCb center did not give zero pull");
        const double left = weight(pi - 1.e-4);
        const double right = weight(-pi + 1.e-4);
        close(left, -0.00982158348465, 1.e-9, "incorrect LHCb weight below pi");
        close(right, -0.00936521860866, 1.e-9, "incorrect LHCb weight above pi");

        if constexpr (std::is_same_v<Model, goldenmodesB_indSU3>) {
            // Use the physical amplitude entry point for the tagged phase ratios.
            this->channels = {"Bdjpsikst0"};
            const auto phaseRatios = [&](double phase, double barPhase) {
                obs.clear();
                amplitudes = {{"Bdjpsikst0_0", {TComplex(1., 0.), TComplex(1., 0.)}},
                              {"Bdjpsikst0_paral", {TComplex(1., phase, true), TComplex(1., barPhase, true)}},
                              {"Bdjpsikst0_perp", {TComplex(1., phase, true), TComplex(1., barPhase, true)}}};
                this->Calculate_UncorrelatedObservables(amplitudes);
                return std::pair<double, double>{obs.at("ACP_delta_paral_Bdjpsikst0"),
                                                 obs.at("ACP_delta_perp_Bdjpsikst0")};
            };
            for (int i = -1; i <= 1; ++i) {
                for (int j = -1; j <= 1; ++j) {
                    const auto ratios = phaseRatios(pi - 0.01 + i*2.*pi, -pi + 0.01 + j*2.*pi);
                    close(ratios.first, -0.02/(2.*pi), 1.e-13, "wrong parallel tag phase ratio");
                    close(ratios.second, 0.02/(2.*pi), 1.e-13, "wrong perpendicular tag phase ratio");
                }
            }
            // Preserve the model's signed denominator away from the branch cut.
            close(phaseRatios(-2.94, -2.92).first, -0.02/5.86, 1.e-13,
                  "wrong parallel tag phase ratio in the native chart");
            close(phaseRatios(2.94, 2.96).second, 0.02/5.90, 1.e-13,
                  "wrong perpendicular tag phase ratio at the published point");

            // Pin the 2pi jump of the lift at center +- pi, so that changing a chart
            // center cannot silently move it towards the data.
            const double paralCut = -2.94 + pi; // ~ +0.20
            const double perpCut = 2.94 - pi;   // ~ -0.20
            close(phaseRatios(paralCut - 0.03, paralCut - 0.01).first, 0.02/(2.*paralCut - 0.04), 1.e-12,
                  "parallel tag phases below the jump were lifted");
            close(phaseRatios(perpCut + 0.01, perpCut + 0.03).second, 0.02/(2.*perpCut + 0.04), 1.e-12,
                  "perpendicular tag phases above the jump were lifted");
            close(phaseRatios(paralCut - 0.01, paralCut + 0.01).first, (0.02 - 2.*pi)/(2.*paralCut - 2.*pi), 1.e-12,
                  "parallel tag phase jump is not at center + pi");
            close(phaseRatios(perpCut - 0.01, perpCut + 0.01).second, (0.02 - 2.*pi)/(2.*perpCut + 2.*pi), 1.e-12,
                  "perpendicular tag phase jump is not at center - pi");
        }
        std::cout << "PASS: correlated" << (std::is_same_v<Model, goldenmodesB_indSU3> ? " and tagged" : "")
                  << " phase charts\n";
    }
};

// Angle flags travel with the data, survive the copy into corrmeas, and leave
// ordinary entries unwrapped.
void verifyCorrelatedAngleFlag()
{
    constexpr double pi = std::numbers::pi;
    TMatrixDSym corr(2);
    corr.UnitMatrix();
    const CorrelatedGaussianObservables original({dato(3.1, 0.1).asAngle(), dato(3.1, 0.1)}, corr);
    const CorrelatedGaussianObservables block(original);
    if (!block.isAngle(0) || block.isAngle(1))
        throw std::runtime_error("correlated angle flags lost in copy");
    TVectorD prediction(2);
    prediction(0) = 3.1 - 2.*pi;
    prediction(1) = 3.1;
    if (std::abs(block.logweight(prediction)) > 1.e-12)
        throw std::runtime_error("flagged angle was not compared modulo 2pi");
    prediction(1) = 3.1 - 2.*pi;
    const double expected = -0.5*std::pow(2.*pi/0.1, 2);
    if (std::abs(block.logweight(prediction) - expected) > 1.e-9*std::abs(expected)
        || std::abs(block.computeLeaveOneOutWeights(prediction)[2] - expected) > 1.e-9*std::abs(expected))
        throw std::runtime_error("unflagged entry was wrapped");
    std::cout << "PASS: correlated angle flags\n";
}

int main(int argc,char**argv) {
    MPI_Init(&argc,&argv);int status=0,rank=0,size=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&size);
    // Pure likelihoods also run on worker ranks, which skip dense plotting histograms.
    if(rank==(size>1?1:0)) {
    try {
        double ewp=.1,dsu3=.2;
        verifyCorrelatedAngleFlag();
        {Inspect<goldenmodesB> m(dsu3,ewp,true,size>1,size>1);m.verify(false);}
        {InspectPhase<goldenmodesB> m(dsu3,ewp,false,true,false);m.verifyPhaseCharts();}
        {InspectPhase<goldenmodesB_indSU3> m(ewp,false,true,false);m.verifyPhaseCharts();}
        for(const std::string mode: {"abs","complex","reim"}) {
            Inspect<goldenmodesB_indSU3> m(ewp,true,true,true,.3,true,false,false,false,false,false);
            m.SetSU3Weight(mode);m.verify(true);
        }
    }catch(const std::exception&e){std::cerr<<e.what()<<'\n';status=1;}
    }
    MPI_Bcast(&status,1,MPI_INT,size>1?1:0,MPI_COMM_WORLD);
    MPI_Finalize();return status;
}
