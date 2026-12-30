#ifndef GOLDENMODESB_INDSU3_H
#define GOLDENMODESB_INDSU3_H

#include <BAT/BCModel.h>
#include "CKM.h"
#include <BAT/BCH2D.h>
#include <TH2D.h>
#include <map>
#include <random>
#include <unordered_map>
#include <TComplex.h>
#include <string>
#include <tuple>
#include <algorithm>
#include <unordered_set>
#include <cmath>
#include <stdexcept>

#include "histo.h"
#include "dato.h"
#include "CorrelatedGaussianObservables.h"
#include "LikelihoodWeights.h"

using namespace std;

// -------------------------------------------------------------------
// goldenmodesB_indSU3: Independent-SU3 variant of goldenmodesB
//
// All tilde amplitude parameters (Ẽ₂, P̃₂^GIM, ẼA₂, Ẽ₁, etc.) that
// were previously related by the delta-chain SU(3) breaking scheme are
// now treated as fully independent BAT parameters.
//
// SU(3) symmetry is imposed as a soft Gaussian constraint in the
// log-likelihood for each pair of adjacent SU(3)-related amplitudes:
//   ΔlogL = -0.5 * |A₁ - A₂|² / ( ((|A₁|+|A₂|)/2)² * σ_SU3² )
//
// EW penguin parameters carry a Gaussian prior with σ = ewp_limit:
//   ΔlogL = -0.5 * |A_EWP|² / ewp_limit²
//
// Constructor arguments:
//   ewp_limit   : σ of the Gaussian prior on EW penguin amplitudes
//                 (0 → EW penguins fixed to zero)
//   BJPSIP/V/BDDb : which channel classes to include
//   su3_sigma_in : if > 0, used as fixed σ_SU3
//                  if ≤ 0, σ_SU3 is added as a free BAT parameter
// -------------------------------------------------------------------
class goldenmodesB_indSU3 : public GoldenModesLikelihoodModel
{
public:
    // PAS reproduces the inputs used for the archived sector-reference chains.
    enum class CMSInputs { Published, PAS };

    goldenmodesB_indSU3(double &ewp_limit, bool BJPSIP = true, bool BJPSIV = true, bool BDDb = true,
                       double su3_sigma_in = 0.3, bool gaussianCKM = false, bool positiveG2tP = false,
                       bool positiveEA1P = false, bool positiveImEA2tP = false, bool smallE2tP = false,
                       bool minimal = false, bool positiveE2tV = false, bool positiveG2tV = false,
                       bool smallEA1P = false, bool positiveG1tD = false, bool positiveA1D = false,
                       bool fullPriorRanges = false, CMSInputs cmsInputs = CMSInputs::Published,
                       bool allocateHistograms = true);
    ~goldenmodesB_indSU3();
    // Ideal truth fixes every lambda_u amplitude, including EWP shared with lambda_c.
    void FixPureSubleading();

    // map to store all the parameters used in amplitudes
    map<string, vector<string>> channelParameters;

    // map with parameter values (filled from BAT each iteration)
    map<string, double> parameterValues;

    map<string, double> obs;

    double LogLikelihood(const vector<double> &parameters) override;
    std::vector<PTDiagnosticPartition> DefinePTDiagnosticPartitions() const override;
    void ClassifyPTDiagnosticRegions(const std::vector<double>& parameters,
                                      std::vector<unsigned>& labels) const override;

    void PrintHistogram();

    bool flagBJPSIP;
    bool flagBJPSIV;
    bool flagBDDb;
    bool flagGaussianCKM;
    // Use the union of all prior regions selected by the positive/small flags.
    bool flagFullPriorRanges;
    bool flagPositiveG2tP;
    bool flagPositiveEA1P;
    bool flagSmallE2tP;
    bool flagPositiveImEA2tP;
    bool flagPositiveE2tV;
    bool flagPositiveG2tV;
    bool flagMinimal;
    bool flagSmallEA1P;
    bool flagPositiveG1tD;
    bool flagPositiveA1D;
    // channel lists
    vector<string> channelNames = {"Bpjpsipp", "Bpjpsikp", "Bdjpsip0", "Bdjpsik0s", "Bdjpsik0l", "Bdjpsik0", "Bdjpsieta", "Bdjpsietap", "Bsjpsip0", "Bsjpsik0s", "Bsjpsik0l", "Bsjpsik0b", "Bsjpsieta", "Bsjpsietap", "Bpjpsirp", "Bpjpsikstp", "Bdjpsirho0", "Bdjpsikst0", "Bdjpsiphi", "Bdjpsiom", "Bsjpsirho0", "Bsjpsikbst0", "Bsjpsiphi", "Bsjpsiom", "Bpdpd0b", "Bpdspd0b", "Bddpdm", "Bddspdm", "Bddspdsm", "Bdd0d0b", "Bsdpdm", "Bsdpdsm", "Bsdspdsm", "Bsd0d0b"};
    vector<string> channelNamesSU3;
    vector<string> pseudoscalarMesonChannelsSU3 = {"Bdjpsik0", "Bdjpsip0", "Bdjpsieta8", "Bdjpsieta1", "Bpjpsikp", "Bpjpsipp", "Bsjpsip0", "Bsjpsik0b", "Bsjpsieta8", "Bsjpsieta1"};
    vector<string> vectorMesonChannels = {
        "Bpjpsirhop", "Bpjpsikstp", "Bdjpsirho0", "Bdjpsikst0", "Bdjpsiphi", "Bdjpsiom", "Bsjpsirho0", "Bsjpsikbst0", "Bsjpsiphi", "Bsjpsiom"};
    vector<string> vectorMesonChannelsSU3 = {"Bsjpsiphi", "Bsjpsiom", "Bsjpsikbst0", "Bsjpsirho0", "Bdjpsiom", "Bdjpsikst0", "Bdjpsirho0", "Bdjpsiphi", "Bpjpsikstp", "Bpjpsirhop"};
    vector<string> pseudoscalarMesonChannels = {"Bpjpsipp", "Bpjpsikp", "Bdjpsip0", "Bdjpsik0s", "Bdjpsik0l", "Bdjpsik0", "Bdjpsieta", "Bdjpsietap", "Bsjpsip0", "Bsjpsik0s", "Bsjpsik0l", "Bsjpsik0b", "Bsjpsieta", "Bsjpsietap"};
    vector<string> ddbarChannels = {"Bpdpd0b", "Bpdspd0b", "Bddpdm", "Bddspdm", "Bddspdsm", "Bdd0d0b", "Bsdpdm", "Bsdpdsm", "Bsdspdsm", "Bsd0d0b"};
    vector<string> ddbarChannelsSU3 = {"Bsdspdsm", "Bsdpdsm", "Bsdpdm", "Bsd0d0b", "Bddspdsm", "Bddspdm", "Bddpdm", "Bdd0d0b", "Bpdpd0b", "Bpdspd0b"};

    vector<string> channels;

    // physical constants
    const double m_Bp = 5.27941;
    const double m_Bd = 5.27972;
    const double m_Bs = 5.36693;
    const double tau_Bp = 1.638e-12;
    const double tau_Bd = 1.517e-12;
    const double tau_Bs = 1.5195e-12;
    const double h_t = 6.582119569e-25;
    const double G_F = 1.1663788e-5;

    map<string, double> mesonMasses = {
        {"jpsi", 3.09690}, {"k0", 0.49761}, {"k0s", 0.49761}, {"k0l", 0.49761},
        {"k0b", 0.49761}, {"p0", 0.134976}, {"kp", 0.49367}, {"pp", 0.139570},
        {"om", 0.78266}, {"ph", 1.019461}, {"rh", 1.465},
        {"rho0", 0.77526}, {"rhop", 0.77511}, {"kst", 0.845}, {"kbst", 0.845},
        {"dp", 1.86966}, {"dm", 1.86966}, {"d0b", 1.86484}, {"d0", 1.86484},
        {"dsp", 1.96835}, {"dsm", 1.96835}, {"eta", 0.547862}, {"etap", 0.95778}};

    pair<string, pair<string, string>> parseChannel(const string &channel) const;
    double getBMesonLifetime(const string &bMeson) const;
    double getBMesonMass(const string &bMeson) const;

    void DefineParameters(const string &channel);
    map<string, double> DeclareParameters();

    // Direct-lookup getter (no delta-chain resolution)
    TComplex getPar(const string &name) const;

    void SetParameterValue(const string &paramName, double value);
    double getParameterValue(const string &paramName) const;

    map<string, dato> getMeas() const { return meas; }
    void setMeas(const map<string, dato> &newMeas) { meas = newMeas; }

    map<string, double> CalculatePolarizations(
        pair<TComplex, TComplex> &amplitude_0,
        pair<TComplex, TComplex> &amplitude_paral,
        pair<TComplex, TComplex> &amplitude_perp);

    void compute_decay_amplitudes(const string &channel);

    double CalculateBR(TComplex amplitude, TComplex amplitude_conj, const string &channel) const;
    double CalculateAcp(const TComplex &amplitude, const TComplex &conjugate_amplitude) const;
    double CalculateAlpha(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel);
    double CalculateC(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel);
    pair<double, double> CalculateS(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel);
    tuple<double, double, double> CalculatePhiAndLambda(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel);
    pair<vector<string>, string> extractChannelFromCorrKey(const string &corr_key);
    map<string, double> getPolarizationParams(const string &channel, const map<string, pair<TComplex, TComplex>> &amplitude_map);

    double Calculate_UncorrelatedObservables(map<string, pair<TComplex, TComplex>> &amplitude_map);
    double Calculate_CorrelatedObservables(map<string, pair<TComplex, TComplex>> &amplitude_map);

    // SU(3) and EWP penalty functions
    double CalculateSU3Penalty(double sigma) const;
    double CalculateEWPPenalty() const;

    // Switch SU(3) weight modes: "abs", "complex", or "reIm" (default: "abs")
    void SetSU3Weight(const string &weight) { su3_weight = weight; }

    void MCMCUserIterationInterface() override;
    void SaveHistograms(const string &filename);
    void PrintObservablePulls(const string &filename);

    // Opt-in, read-only replay audit. The production likelihood is unchanged.
    void LoadFutureLikelihood(const string& path);
    void SetFutureEnabled(bool v) { if (v && futureCoordinates.empty()) throw std::runtime_error("No future dataset loaded"); futureEnabled=v; }
    double LastExperimentalLogLikelihood() const { return lastExperimentalLL; }
    void EnableForecastAudit(bool enable = true) { forecastAudit = enable; }
    const map<string,double>& ForecastPredictions() const { return forecastPredictions; }
    const map<string,unsigned>& ForecastCounts() const { return forecastCounts; }
    void ExportForecastAudit(const string& prefix) const;


private:
    bool futureEnabled = false;
    double lastExperimentalLL = 0.;
    struct FutureCoordinate { string key; double center, sigma; bool angle; };
    struct FuturePrecisionTerm { size_t i,j; double value; };
    vector<FutureCoordinate> futureCoordinates;
    vector<FuturePrecisionTerm> futurePrecision;
    double EvaluateFutureExperimental() const;
    bool forecastAudit = false;
    map<string,double> forecastPredictions;
    map<string,bool> forecastAngles;
    map<string,unsigned> forecastCounts;
    void RecordForecastPrediction(const string& name, double prediction, bool angle);
    double ForecastGaussian(const string& name, double residual, double sigma, bool angle=false);
    mutable std::vector<std::pair<unsigned, unsigned>> ptRegionIndices;
    bool zeroSubleading = false;
    bool hasZeroSignal(const string& channel) const
    {
        // The rho0 prefix includes all three transversities.
        return zeroSubleading && (channel == "Bsjpsip0" || channel.rfind("Bsjpsirho0", 0) == 0);
    }
    TComplex lam_bs_c, lam_bs_u, lam_bd_c, lam_bd_u;
    TComplex lamst_bs_c, lamst_bs_u, lamst_bd_c, lamst_bd_u;

    double ewp_limit = 0.0;
    double su3_sigma = 0.3;    // fixed value (used when su3_sigma_is_free = false)
    bool su3_sigma_is_free = false;
    string su3_weight = "abs"; // if "abs", penalise |A1| - |A2| using the stored _abs parameters directly (arg is never read);
                               // if "complex", penalise |A1 - A2| using re/im derived from abs/arg; if "reIm", penalise Re and Im parts separately (also derived from abs/arg)
    bool ckm_gaussian_prior = false; // if true, use Gaussian priors on CKM parameters

    // List of adjacent SU(3)-related amplitude base-name pairs
    // (each entry is a pair of base-names, getPar() is called on each)
    vector<pair<string, string>> su3Pairs;

    // List of EW-penguin parameter base names (for Gaussian prior)
    vector<string> ewpParamBaseNames;

    map<string, dato> meas;
    map<string, dato> newmeas;
    Histos histos;
    map<string, CorrelatedGaussianObservables> corrmeas;
    map<string, vector<string>> corrmeas_channels;
    unordered_set<string> referenceAmplitudes;
    map<string, pair<TComplex, TComplex>> amplitude_map;
        // ---- leading / subleading amplitude bookkeeping ----------------------
    // For every channel (and every polarization in the V sector) we store the
    // two hadronic brackets defined by
    //
    //     A = lambda_c * leading + lambda_u * subleading
    //
    // i.e. before the overall CKM normalisation, which cancels in the ratio.
    map<string, pair<TComplex, TComplex>> amplitude_parts;

    void setAmplitudeParts(const string &key,
                           const TComplex &leading,
                           const TComplex &subleading)
    {
        if (zeroSubleading && (subleading.Re() != 0. || subleading.Im() != 0.))
            throw std::logic_error("Nonzero lambda_u bracket in ideal truth for " + key);
        amplitude_parts[key] = make_pair(leading, subleading);
    }

    // key_out = factor * key_in   (used for the K_S / K_L states)
    void scaleAmplitudeParts(const string &key_in, const string &key_out,
                             double factor)
    {
        auto it = amplitude_parts.find(key_in);
        if (it == amplitude_parts.end()) return;
        amplitude_parts[key_out] = make_pair(factor * it->second.first,
                                             factor * it->second.second);
    }

    // key_out = c1 * key1 + c2 * key2   (used for the eta / eta' mixing)
    void combineAmplitudeParts(const string &key_out,
                               const string &key1, double c1,
                               const string &key2, double c2)
    {
        auto i1 = amplitude_parts.find(key1);
        auto i2 = amplitude_parts.find(key2);
        if (i1 == amplitude_parts.end() || i2 == amplitude_parts.end()) return;
        amplitude_parts[key_out] =
            make_pair(c1 * i1->second.first  + c2 * i2->second.first,
                      c1 * i1->second.second + c2 * i2->second.second);
    }

    // Keys for which the |subleading / leading| histogram is booked and filled.
    // The bare name of a vector channel is skipped: only its three transversity
    // components carry an amplitude of their own.
    vector<string> ratioKeys() const
    {
        vector<string> keys;
        for (const auto &ch : channels) {
            if (hasZeroSignal(ch) || find(vectorMesonChannels.begin(), vectorMesonChannels.end(), ch)
                != vectorMesonChannels.end())
                continue;
            keys.push_back(ch);
        }
        return keys;
    }

    // Helper: add a SU(3) pair (base names, without _abs/_arg)
    // For vector channels (isVector=true) all three polarizations are registered
    void addSU3Pair(const string &param1, const string &param2, bool isVector = false)
    {
        if (!isVector) {
            su3Pairs.push_back({param1, param2});
        } else {
            for (const string &pol : {"_0", "_paral", "_perp"}) {
                su3Pairs.push_back({param1 + pol, param2 + pol});
            }
        }
    }

    // Helper: register an EW penguin base name (only once)
    void registerEWP(const string &baseName)
    {
        if (find(ewpParamBaseNames.begin(), ewpParamBaseNames.end(), baseName) == ewpParamBaseNames.end())
            ewpParamBaseNames.push_back(baseName);
    }

    // Helper: signed angular difference wrapped into (-pi, pi]
    double AngleDiff(double pred, double meas) const
    {
        return std::remainder(pred - meas, 2.0 * M_PI);
    }

    // Helper: wrap an angle into (-pi, pi]
    double WrapAngle(double x) const
    {
        return std::remainder(x, 2.0 * M_PI);
    }

    // Helper: circular mean of two angles
    double CircularMean2(double a, double b) const
    {
        double x = std::cos(a) + std::cos(b);
        double y = std::sin(a) + std::sin(b);

        // Exactly opposite angles: circular mean is undefined.
        // Returning 0 avoids NaN, but if this happens often it signals ambiguity.
        if (std::abs(x) < 1e-14 && std::abs(y) < 1e-14)
            return 0.0;

        return std::atan2(y, x);
    }

    // Helper: circular mean of three angles weighted by w0, w1, w2
    double CircularMeanWeighted3(double a0, double w0,
                                  double a1, double w1,
                                  double a2, double w2) const
    {
        double x = w0 * std::cos(a0) + w1 * std::cos(a1) + w2 * std::cos(a2);
        double y = w0 * std::sin(a0) + w1 * std::sin(a1) + w2 * std::sin(a2);

        if (std::abs(x) < 1e-14 && std::abs(y) < 1e-14)
            return 0.0;

        return std::atan2(y, x);
    }

    // Helper: infer the polarization label ("paral", "perp", "0") from an observable name
    string GetPolarizationLabel(const string &obs_name) const
    {
        if (obs_name.find("_paral_") != string::npos ||
            obs_name.find("paral_") == 0)
            return "paral";

        if (obs_name.find("_perp_") != string::npos ||
            obs_name.find("perp_") == 0)
            return "perp";

        if (obs_name.find("_0_") != string::npos ||
            obs_name.find("_0") != string::npos ||
            obs_name.find("0_") == 0)
            return "0";

        return "";
    }

    string addPolarizationSuffix(string amplitude, string suffix) const
    {
        size_t pos_abs = amplitude.find("_abs");
        size_t pos_arg = amplitude.find("_arg");
        if (pos_abs != string::npos)
            amplitude.insert(pos_abs, suffix);
        else if (pos_arg != string::npos)
            amplitude.insert(pos_arg, suffix);
        else {
            cerr << "Target substring not found!" << endl;
            exit(1);
        }
        return amplitude;
    }

    int evaluatedevts;

    // Add a direct independent amplitude parameter (BAT variable)
    void addAmplitudeParameter(const string &amplitudeName, const double &lowerLimit, const double &upperLimit, bool isVectorChannel = false)
    {
        if (!isVectorChannel) {
            if (!referenceAmplitudes.count(amplitudeName)) {
                AddParameter(amplitudeName, lowerLimit, upperLimit);
                referenceAmplitudes.emplace(amplitudeName);
            }
        } else {
            vector<string> polarizations = {"_0", "_paral", "_perp"};
            for (const auto &pol : polarizations) {
                string fullName = addPolarizationSuffix(amplitudeName, pol);
                if (!referenceAmplitudes.count(fullName)) {
                    AddParameter(fullName, lowerLimit, upperLimit);
                    referenceAmplitudes.emplace(fullName);
                }
            }
        }
    }
};

#endif // GOLDENMODESB_INDSU3_H
