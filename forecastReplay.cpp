#include "goldenmodesB_indSU3.h"
#include <mpi.h>
#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TObjArray.h>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <stdexcept>
#include <set>

// Single-rank offline evaluation. No MCMC and no changes to input file.
int main(int argc, char** argv) {
    MPI_Init(&argc,&argv);
    int size=0; MPI_Comm_size(MPI_COMM_WORLD,&size);
    int status=0;
    try {
        if (size!=1) throw std::runtime_error("Run forecastReplay with one MPI rank");
        if (argc<3) throw std::runtime_error("Usage: forecastReplay COLD.root PREFIX [--sectors P|V|D|PVD] [--joint-state] [--stride N] [--max-per-chain N] [--ewp X] [--su3 X] [--su3-weight abs] [--cms-inputs published|pas] [--corrected] [--check-future DATASET] [--allow-logl-mismatch] [--zero-subleading]");
        std::string input=argv[1], prefix=argv[2], weight="abs";
        using CMSInputs = goldenmodesB_indSU3::CMSInputs;
        CMSInputs cmsInputs = CMSInputs::Published;
        unsigned long long stride=1, maxPerChain=0;
        double ewp=.03, su3=.3; bool allow=false, joint=false, zeroSubleading=false; std::string futureFile, sectors="PVD";
        for(int i=3;i<argc;++i) {
            std::string key=argv[i];
            if(key=="--corrected") { continue; } // Luca baseline always counts BR(Bd->J/psi K0) once.
            if(key=="--zero-subleading") { zeroSubleading=true; continue; }
            if(key=="--joint-state") { joint=true; continue; }
            if(key=="--allow-logl-mismatch") { allow=true; continue; }
            if(i+1>=argc) throw std::runtime_error("Missing value for "+key);
            std::string value=argv[++i];
            if(key=="--stride") stride=std::stoull(value);
            else if(key=="--sectors") sectors=value;
            else if(key=="--max-per-chain") maxPerChain=std::stoull(value);
            else if(key=="--ewp") ewp=std::stod(value);
            else if(key=="--su3") su3=std::stod(value);
            else if(key=="--su3-weight") weight=value;
            else if(key=="--cms-inputs") {
                if(value=="published") cmsInputs=CMSInputs::Published;
                else if(value=="pas") cmsInputs=CMSInputs::PAS;
                else throw std::runtime_error("--cms-inputs must be published or pas");
            }
            else if(key=="--check-future") futureFile=value;
            else throw std::runtime_error("Unknown option "+key);
        }
        if(!stride || !std::isfinite(su3) || su3<=0 || !std::isfinite(ewp) || ewp<0)
            throw std::runtime_error("Invalid settings");
        if(sectors!="P" && sectors!="V" && sectors!="D" && sectors!="PVD")
            throw std::runtime_error("Invalid sectors");
        if((joint || !futureFile.empty()) && sectors!="PVD")
            throw std::runtime_error("Joint state / future likelihood requires PVD");
        if(joint && allow) throw std::runtime_error("Joint state does not have a stored likelihood");
        const bool useP=sectors.find('P')!=std::string::npos;
        const bool useV=sectors.find('V')!=std::string::npos;
        const bool useD=sectors.find('D')!=std::string::npos;
        goldenmodesB_indSU3 model(ewp,useP,useV,useD,su3,true,false,false,false,false,false,
                                  false,false,false,false,false,true,cmsInputs,/*allocateHistograms=*/false);
        if(zeroSubleading) model.FixPureSubleading();
        model.SetSU3Weight(weight); model.EnableForecastAudit();
        if(!futureFile.empty()) { model.LoadFutureLikelihood(futureFile); model.SetFutureEnabled(false); }
        std::unique_ptr<TFile> f;
        TTree* t=nullptr;
        TLeaf *chain=nullptr,*iteration=nullptr,*phase=nullptr,*logl=nullptr,*logp=nullptr,*logPrior=nullptr;
        std::vector<TLeaf*> leaves;
        std::vector<double> pars(model.GetNParameters());
        if(joint) {
            std::ifstream in(input);
            if(!in) throw std::runtime_error("Cannot open joint state");
            std::map<std::string,double> values;
            std::string name; double value;
            while(in>>name>>value) {
                if(!std::isfinite(value)||!values.emplace(name,value).second)
                    throw std::runtime_error("Invalid or repeated parameter: "+name);
            }
            if(!in.eof() || values.size()!=pars.size()) throw std::runtime_error("Joint state parameter count/format mismatch");
            for(unsigned i=0;i<pars.size();++i) {
                name=model.GetParameter(i).GetName();
                if(!values.count(name)) throw std::runtime_error("Missing joint parameter: "+name);
                pars[i]=values.at(name);
                const auto& parameter=model.GetParameter(i);
                if(pars[i]<parameter.GetLowerLimit()-1.e-12 || pars[i]>parameter.GetUpperLimit()+1.e-12 ||
                   (parameter.Fixed() && std::abs(pars[i]-parameter.GetFixedValue())>1.e-12))
                    throw std::runtime_error("Joint parameter outside prior range: "+name);
            }
        } else {
            f.reset(TFile::Open(input.c_str(),"READ"));
            if(!f || f->IsZombie()) throw std::runtime_error("Cannot open input ROOT file");
            t=dynamic_cast<TTree*>(f->Get("model_mcmc"));
            if(!t) throw std::runtime_error("model_mcmc not found: use cold_chains.root");
            t->SetBranchStatus("*",0);
            auto leaf=[&](const std::string& name)->TLeaf* {
                auto* b=t->GetBranch(name.c_str());
                if(!b || !b->GetListOfLeaves() || b->GetListOfLeaves()->GetEntries()!=1)
                    throw std::runtime_error("Missing or nonscalar branch: "+name);
                t->SetBranchStatus(name.c_str(),1);
                return dynamic_cast<TLeaf*>(b->GetListOfLeaves()->At(0));
            };
            chain=leaf("Chain"); iteration=leaf("Iteration"); phase=leaf("Phase");
            logl=leaf("LogLikelihood"); logp=leaf("LogProbability");
            if(t->GetBranch("LogPrior")) logPrior=leaf("LogPrior");
            for(unsigned i=0;i<pars.size();++i) leaves.push_back(leaf(model.GetParameter(i).GetSafeName()));
        }
        std::ofstream out(prefix+"_predictions.tsv");
        if(!out) throw std::runtime_error("Cannot open predictions output");
        out<<std::setprecision(17);
        std::vector<std::string> rawNames, predNames;
        std::map<string,unsigned> expectedCounts;
        std::map<unsigned,unsigned long long> seen, written;
        unsigned long long total=0; double maxDiff=0., maxPriorDiff=0.;
        for(Long64_t entry=0;entry<(joint?1:t->GetEntries());++entry) {
            unsigned c=0; double iter=0., probability=std::numeric_limits<double>::quiet_NaN();
            if(!joint) {
                if(t->GetEntry(entry)<=0) throw std::runtime_error("Cannot read input entry");
                if(int(phase->GetValue())!=1) continue;
                c=unsigned(chain->GetValue());
                auto k=seen[c]++;
                if(k%stride || (maxPerChain && written[c]>=maxPerChain)) continue;
                for(unsigned j=0;j<pars.size();++j) {
                    pars[j]=leaves[j]->GetValue();
                    const auto& p=model.GetParameter(j);
                    if(!std::isfinite(pars[j]) || pars[j]<p.GetLowerLimit()-1.e-12 ||
                       pars[j]>p.GetUpperLimit()+1.e-12 ||
                       (p.Fixed() && std::abs(pars[j]-p.GetFixedValue())>1.e-12))
                        throw std::runtime_error("Parameter outside replay prior at entry "+
                                                 std::to_string(entry)+": "+p.GetName());
                }
                iter=iteration->GetValue(); probability=logp->GetValue();
            }
            double ll=model.LogLikelihood(pars), old=joint?std::numeric_limits<double>::quiet_NaN():logl->GetValue();
            if(!std::isfinite(ll)||(!joint&&!std::isfinite(old))) throw std::runtime_error("Nonfinite likelihood at entry "+std::to_string(entry));
            if(!joint) {
                // BAT stores log posterior = log prior + log likelihood for cold samples.
                // The old D-only phi_s constraint and the EWP widths only affect the prior.
                const double storedPrior=logPrior ? logPrior->GetValue() : probability-old;
                const double replayPrior=model.LogAPrioriProbability(pars);
                const double priorDiff=std::abs(replayPrior-storedPrior);
                if(!std::isfinite(storedPrior) || !std::isfinite(replayPrior) ||
                   priorDiff>1.e-5+1.e-8*std::abs(storedPrior))
                    throw std::runtime_error("Prior mismatch at entry "+std::to_string(entry)+
                        ": replay="+std::to_string(replayPrior)+", stored="+std::to_string(storedPrior)+
                        ". Check the chain's prior settings, including phi_s and --ewp.");
                maxPriorDiff=std::max(maxPriorDiff,priorDiff);
                double diff=std::abs(ll-old); maxDiff=std::max(maxDiff,diff);
                if(diff>1.e-5+1.e-8*std::abs(old) && !allow)
                    throw std::runtime_error("Likelihood mismatch at entry "+std::to_string(entry)+": replay="+std::to_string(ll)+", stored="+std::to_string(old)+". Check model version/settings.");
            }
            const auto& preds=model.ForecastPredictions();
            if(total==0) {
                model.ExportForecastAudit(prefix); expectedCounts=model.ForecastCounts();
                for(const auto& kv:model.obs) rawNames.push_back(kv.first);
                for(const auto& kv:preds) predNames.push_back(kv.first);
                out<<"entry\tchain\titeration\tlog_probability\tlog_likelihood_stored\tlog_likelihood_replayed";
                for(const auto& n:rawNames) out<<"\tobs__"<<n;
                for(unsigned i=0;i<pars.size();++i) out<<"\tpar__"<<model.GetParameter(i).GetName();
                for(const auto& n:predNames) out<<"\tpred__"<<n;
                out<<"\tlog_likelihood_experimental_old";
                if(!futureFile.empty()) out<<"\tlog_likelihood_experimental_future\tlog_likelihood_future";
                out<<'\n';
            }
            if(model.ForecastCounts()!=expectedCounts || preds.size()!=predNames.size())
                throw std::runtime_error("Active measurement schema changed at entry "+std::to_string(entry));
            out<<entry<<'\t'<<c<<'\t'<<iter<<'\t'<<probability<<'\t'<<old<<'\t'<<ll;
            for(const auto& n:rawNames) { auto it=model.obs.find(n); out<<'\t'<<(it==model.obs.end()?std::numeric_limits<double>::quiet_NaN():it->second); }
            for(double v:pars) out<<'\t'<<v;
            for(const auto& n:predNames) out<<'\t'<<preds.at(n);
            double oldExp=model.LastExperimentalLogLikelihood();
            out<<'\t'<<oldExp;
            if(!futureFile.empty()) {
                model.SetFutureEnabled(true); double futureLL=model.LogLikelihood(pars);
                double newExp=model.LastExperimentalLogLikelihood(); model.SetFutureEnabled(false);
                if(std::abs((ll-oldExp)-(futureLL-newExp))>1.e-8)
                    throw std::runtime_error("Non-experimental likelihood changed in forecast");
                out<<'\t'<<newExp<<'\t'<<futureLL;
            }
            out<<'\n'; ++written[c]; ++total;
            if(total%1000==0) std::cerr<<"Replayed "<<total<<" samples\n";
        }
        if(!total) throw std::runtime_error("No Phase=1 samples found");
        if(!out) throw std::runtime_error("Write failed");
        if(joint) std::cout<<"Joint synthetic reference state (no stored likelihood to compare)\n";
        std::cout<<"Replayed "<<total<<" samples; max |delta logL|="<<maxDiff<<"\n";
        if(!joint) std::cout<<"max |delta logPrior|="<<maxPriorDiff<<"\n";
        for(auto kv:written) std::cout<<"Chain "<<kv.first<<": "<<kv.second<<"\n";
        if(allow) std::cout<<"WARNING: likelihood-match requirement disabled; diagnostic use only\n";
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; status=1; }
    MPI_Finalize(); return status;
}
