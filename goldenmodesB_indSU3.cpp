#include "goldenmodesB_indSU3.h"
#include <mpi.h>
#include "dato.h"
#include "PDGAverage.h"
#include "CKM.h"
#include <TFile.h>
#include "Pull.h"
#include "BaseMacros.h"
#include <BAT/BCMath.h>
#include <BAT/BCGaussianPrior.h>
#include <TComplex.h>
#include <TRandom.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <complex>
#include <vector>
#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <iomanip>
#include <limits>
#include <TRandom3.h>
#include <cmath>
#include <TMatrixD.h>
#include <TDecompChol.h>
#include <iostream>
#include <fstream>
using namespace std;

// ---------------------------------------------------------

static CKMParameters ckm;

namespace {
// Phase chart used by LHCb for Bd -> J/psi K* (arXiv:1307.2782, Tables 4 and 7).
constexpr double bdKstarParallelCenter = -2.94;
constexpr double bdKstarPerpendicularCenter = 2.94;
} // namespace


goldenmodesB_indSU3::goldenmodesB_indSU3(double &ewp_limit_in, bool BJPSIP, bool BJPSIV, bool BDDb,
                                         double su3_sigma_in, bool gaussianCKM, bool positiveG2tP,
                                         bool positiveEA1P, bool positiveImEA2tP, bool smallE2tP,
                                         bool minimal, bool positiveE2tV, bool positiveG2tV,
                                         bool smallEA1P, bool positiveG1tD, bool positiveA1D,
                                         bool fullPriorRanges, CMSInputs cmsInputs, bool allocateHistograms)
    : GoldenModesLikelihoodModel(), histos(obs)
{
    
    flagBJPSIP = BJPSIP;
    flagBJPSIV = BJPSIV;
    flagBDDb = BDDb;
    flagGaussianCKM = gaussianCKM;
    flagFullPriorRanges = fullPriorRanges;
    flagPositiveG2tP = positiveG2tP;
    flagPositiveEA1P = positiveEA1P;
    flagSmallEA1P = smallEA1P;
    flagPositiveImEA2tP = positiveImEA2tP;
    flagSmallE2tP = smallE2tP; 
    flagPositiveE2tV = positiveE2tV;
    flagPositiveG2tV = positiveG2tV;
    flagPositiveG1tD = positiveG1tD;
    flagPositiveA1D = positiveA1D;
    flagMinimal = minimal;
    int mpi_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    const bool fillHistograms = allocateHistograms && mpi_rank == 0;
    if (fillHistograms)
        TH1::SetDefaultBufferSize(1000000);
    ewp_limit = ewp_limit_in;
    ckm_gaussian_prior = gaussianCKM;
    if (su3_sigma_in > 0.) {
        su3_sigma = su3_sigma_in;
        su3_sigma_is_free = false;
    } else {
        su3_sigma = 0.3;
        su3_sigma_is_free = true;
    }
    cout << "constructor for goldenmodesB_indSU3 called: inserting the experimental data" << endl;
    vector<dato> data;
    PDGAverage pdgaverage;
    evaluatedevts = 0;


    if (BJPSIP)
    {
        channels.insert(channels.end(), pseudoscalarMesonChannels.begin(), pseudoscalarMesonChannels.end());
        channelNamesSU3.insert(channelNamesSU3.end(), pseudoscalarMesonChannelsSU3.begin(), pseudoscalarMesonChannelsSU3.end());
    }
    if (BJPSIV)
    {
        channels.insert(channels.end(), vectorMesonChannels.begin(), vectorMesonChannels.end());
        channelNamesSU3.insert(channelNamesSU3.end(), vectorMesonChannelsSU3.begin(), vectorMesonChannelsSU3.end());
        vector<string> polarizedChannels;
        for (const auto &chan : vectorMesonChannels)
        {
            polarizedChannels.push_back(chan + "_0");
            polarizedChannels.push_back(chan + "_paral");
            polarizedChannels.push_back(chan + "_perp");
        }
        channels.insert(channels.end(), polarizedChannels.begin(), polarizedChannels.end());
    }
    if (BDDb)
    {
        channels.insert(channels.end(), ddbarChannels.begin(), ddbarChannels.end());
        channelNamesSU3.insert(channelNamesSU3.end(), ddbarChannelsSU3.begin(), ddbarChannelsSU3.end());
    }

    DeclareParameters(); // Ensure parameters are defined

    // Add delta phi parameters for Bd and Bs mixing
    AddParameter("myphid", -M_PI/2., M_PI/2.); // in rad
    AddParameter("myphis", -M_PI/2., M_PI/2.); // in rad

    // If su3_sigma is free, add it as a BAT parameter (before CKM params)
    if (su3_sigma_is_free) {
        AddParameter("su3_sigma", 0.01, 2.0);
    }

    // Add CKM parameters directly in the constructor
    AddParameter("CKM_Vud", 0.97432-5*0.00015, 0.97432+5*0.00015);
    AddParameter("CKM_Vcb", 0.04118-5*0.00076, 0.04118+5*0.00076);
    AddParameter("CKM_Vub", 0.00382-5*0.00034, 0.00382+5*0.00034);
    AddParameter("CKM_gamma", (65.7-5*2.5)/180.0 * M_PI, (65.7+5*2.5)/180.0 * M_PI);

    // Add mixing angle between eta1 and eta8
       AddParameter("theta_P", -30. / 180.0 * M_PI, 0.); // in rad
    // Add mixing angle between eta1 and eta8
    // AddParameter("theta_P",             (-15.4 - 0.2) / 180.0 * M_PI,   (-15.4 + 0.2) / 180.0 * M_PI); // diagnostic: almost fixed

    SetPriorConstantAll();

    if (!BJPSIP)
        GetParameter("myphid").SetPrior(make_shared<BCGaussianPrior>(0.700, 0.015)); // in rad
    if (!BJPSIV && !BDDb)
        GetParameter("myphis").SetPrior(make_shared<BCGaussianPrior>(-0.037, 0.006)); // in rad

    // Workers and offline replay only evaluate the likelihood.
    SetFlagFillHistograms(fillHistograms, fillHistograms);

    // Use lattice QCD result for theta_P
    GetParameter("theta_P").SetPrior(make_shared<BCGaussianPrior>(-15.4 / 180.0 * M_PI, 2.0 / 180.0 * M_PI)); // in rad from 2503.09895

    // CKM-fixed benchmark: fix the three CKM moduli, retain the Gaussian gamma prior.
    if (ckm_gaussian_prior) {
        GetParameter("CKM_Vud").Fix(0.97432);
        GetParameter("CKM_Vcb").Fix(0.04118);
        GetParameter("CKM_Vub").Fix(0.00382);
        GetParameter("CKM_gamma").SetPrior(make_shared<BCGaussianPrior>(65.7/180.0 * M_PI, 2.5/180.0 * M_PI));
    }

    // Set a Gaussian prior on the EW penguin amplitude modulus (better for MCMC than a log-likelihood penalty);
    // the phase (_arg) is left with its default uniform prior since it carries no directional preference.
    if (ewp_limit > 0.) {
        for (const auto &name : ewpParamBaseNames) {
            try {
                GetParameter(name + "_abs").SetPrior(make_shared<BCGaussianPrior>(0., ewp_limit));
            } catch (...) {}
        }
    }

    vector<dato> CorrData;
    TMatrixDSym CorrStat(2);
    TMatrixDSym CorrSyst(2);
    vector<string> names;

    // For publications that provide a statistical correlation matrix but no
    // systematic covariance, take the published systematic errors as diagonal.
    const auto withDiagonalSystematics = [](const vector<dato>& measurements,
                                            const TMatrixDSym& statCorrelation) {
        TMatrixDSym systCorrelation(statCorrelation.GetNrows());
        systCorrelation.UnitMatrix();
        return CorrelatedGaussianObservables(measurements, statCorrelation, systCorrelation);
    };

    if (BJPSIP)
    {

        /////////////////////////////
        // Bdjpsik0
        /////////////////////////////

        // BR measurements
        data.push_back(dato(9.02e-4, 0.10e-4, 0.26e-4)); // Belle:2019xld
        data.push_back(dato(8.1e-4, 0.9e-4, 0.6e-4));    // Belle:2019avj
        data.push_back(dato(8.85e-4, 1.35e-4, 0.1e-4));  // BaBar:2007esv
        data.push_back(dato(8.69e-4, 0.22e-4, 0.30e-4)); // BaBar:2004htr
        data.push_back(dato(9.5e-4, 0.8e-4, 0.6e-4));    // CLEO:2000emb
        data.push_back(dato(11.5e-4, 2.3e-4, 1.7e-4));   // CDF:1995izg
        data.push_back(dato(6.93e-4, 4.07e-4, 0.04e-4)); // CLEO:1991roe
        data.push_back(dato(9.24e-4, 7.21e-4, 0.05e-4)); // ARGUS:1990jet

        pdgaverage.setData(data);
        pdgaverage.setName("BRBdjpsik0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // CP asymmetries

        // uncorrelated data first

        // CBdjpsik0s
        data.push_back(dato(0.005, 0.021, 0.037)); // Belle:2012paq
        data.push_back(dato(0.026, 0.025, 0.016)); // BaBar:2009byl

        pdgaverage.setData(data);
        pdgaverage.setName("CBdjpsik0s");
        pdgaverage.CalculateAverage();
        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // SBdjpsik0s
        data.push_back(dato(0.670, 0.029, 0.013)); // Belle:2012paq
        data.push_back(dato(0.657, 0.036, 0.012)); // BaBar:2009byl
        data.push_back(dato(0.57, 0.58, 0.06));    // Belle:2012teq
        data.push_back(dato(0.775, 0.425));        // CDF:1999ijp
        data.push_back(dato(0.73, 0.93, 0.16));    // ALEPH:2000jem
        data.push_back(dato(3.1, 1.9, 0.5));       // OPAL:1998mtm

        pdgaverage.setData(data);
        pdgaverage.setName("SBdjpsik0s");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // Correlated Measurements

        // CMS arXiv:2612.15107, or CMS-PAS-BPH-26-005 for historical replay.
        const bool usePAS = cmsInputs == CMSInputs::PAS;
        CorrData.push_back(dato(usePAS ? 0.013 : 0.011, 0.011, 0.006)); // C observable
        names.push_back("CBdjpsik0s");
        CorrData.push_back(dato(usePAS ? 0.710 : 0.711, 0.013, 0.009)); // S observable
        names.push_back("SBdjpsik0s");

        // Populate the correlation matrix
        CorrStat(0, 0) = 1.;   // Variance for C
        CorrStat(1, 1) = 1.;   // Variance for S
        CorrStat(0, 1) = CorrStat(1, 0) = usePAS ? 0.27 : 0.25;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bdjpsik0s_CMS2026", withDiagonalSystematics(CorrData, CorrStat)));
        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bdjpsik0s_CMS2026", names));
        CorrData.clear();
        names.clear();

        // Bdjpsik0s : C and S observables from LHCb:2023zcp
        CorrData.push_back(dato(0.010, 0.012)); // C observable
        names.push_back("CBdjpsik0s");
        CorrData.push_back(dato(0.726, 0.014)); // S observable
        names.push_back("SBdjpsik0s");

        // Populate the correlation matrix
        CorrStat(0, 0) = 1.;   // Variance for C
        CorrStat(1, 1) = 1.;   // Variance for S
        CorrStat(0, 1) = 0.41; // Correlation between C and S
        CorrStat(1, 0) = 0.41; // Symmetric part (same as Corr(0, 1))

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bdjpsik0s_LHCb2023", CorrelatedGaussianObservables(CorrData, CorrStat)));
        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bdjpsik0s_LHCb2023", names));
        CorrData.clear();
        names.clear();

        // Bdjpsik0s : C and S observables from Belle-II:2024lwr
        CorrData.push_back(dato(-0.035, 0.026, 0.029)); // C observable
        names.push_back("CBdjpsik0s");
        CorrData.push_back(dato(0.724, 0.035, 0.009)); // S observable
        names.push_back("SBdjpsik0s");

        // Populate the correlation matrix
        CorrStat(0, 0) = 1.; //
        CorrStat(1, 1) = 1.;
        CorrStat(0, 1) = -0.09; // Correlation between C and S
        CorrStat(1, 0) = -0.09; // Symmetric part (same as Corr(0, 1))

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bdjpsik0s_BelleII2024", withDiagonalSystematics(CorrData, CorrStat)));
        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bdjpsik0s_BelleII2024", names));
        CorrData.clear();
        names.clear();

        // CBdjpsik0l
        data.push_back(dato(-0.007, 0.026, 0.029)); // Belle:2012paq
        data.push_back(dato(-0.033, 0.050, 0.027)); // BaBar:2009byl

        pdgaverage.setData(data);
        pdgaverage.setName("CBdjpsik0l");
        pdgaverage.CalculateAverage();
        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // SBdjpsik0l
        data.push_back(dato(0.642, 0.047, 0.021)); // Belle:2012paq
        data.push_back(dato(0.694, 0.061, 0.031)); // BaBar:2009byl

        pdgaverage.setData(data);
        pdgaverage.setName("SBdjpsik0l");
        pdgaverage.CalculateAverage();
        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        if (!flagMinimal) {
        ////////////////////////////
        // Bdjpsip0
        ////////////////////////////

        // BR measurements
        data.push_back(dato(2.00e-5, 0.12e-5, 0.09e-5));              // Belle-II:2024hqw
        data.push_back(dato(1.670e-5, 0.077e-5, 0.069e-5, 0.095e-5)); // LHCb:2024ier
        data.push_back(dato(1.62e-5, 0.11e-5, 0.06e-5));              // Belle:2018nxw
        data.push_back(dato(1.69e-5, 0.14e-5, 0.07e-5));              // BaBar:2008kfx
        data.push_back(dato(2.6e-5, 1.0e-5, 0.2e-5));                 // CLEO:2000emb

        pdgaverage.setData(data);
        pdgaverage.setName("BRBdjpsip0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // CBdjpsip0

        data.push_back(dato(0.155, 0.14, 0.035)); ////Belle:2018nxw
        data.push_back(dato(0.13, 0.12, 0.03));   // Belle-II:2024hqw

        pdgaverage.setData(data);
        pdgaverage.setName("CBdjpsip0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // SBdjpsip0
        data.push_back(dato(0.59, 0.19, 0.03)); ////Belle:2018nxw
        data.push_back(dato(0.88, 0.17, 0.03)); // Belle-II:2024hqw

        pdgaverage.setData(data);
        pdgaverage.setName("SBdjpsip0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // Bdjpsip0 : C and S observables from BaBar:2008kfx
        CorrData.push_back(dato(-0.20, 0.19, 0.03)); // C observable
        names.push_back("CBdjpsip0");
        CorrData.push_back(dato(1.23, 0.21, 0.04)); // S observable
        names.push_back("SBdjpsip0");

        // Populate the correlation matrix
        CorrStat(0, 0) = 1.; //
        CorrStat(1, 1) = 1.;
        CorrStat(0, 1) = CorrStat(1, 0) = -0.197; // BaBar quotes +0.197 for its S; here S is negated.

        // Populate the correlation matrix
        CorrSyst(0, 0) = 1.; //
        CorrSyst(1, 1) = 1.;
        CorrSyst(0, 1) = 0.; // Correlation between C and S
        CorrSyst(1, 0) = 0.; // Symmetric part (same as Corr(0, 1))

        // Insert correlated data for BaBar:2008kfx into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bdjpsip0_BaBar2008", CorrelatedGaussianObservables(CorrData, CorrStat, CorrSyst)));

        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bdjpsip0_BaBar2008", names));
        CorrData.clear();
        names.clear();

        ////////////////////////////
        // Bdjpsieta
        ////////////////////////////

        // BR measurements
        data.push_back(dato(1.235e-5, 0.175e-5, 0.07e-5)); // Chang:2012gnb (Belle full dataset)

        pdgaverage.setData(data);
        pdgaverage.setName("BRBdjpsieta");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // Ratios of BRs

        // BR(Bd->J/psi eta)/BR(Bs->J/psi eta)
        meas.insert(pair<string, dato>("R_Bdjpsieta_Bsjpsieta", dato(2.16e-2, 0.16e-2, 0.05e-2, 0.07e-2))); // LHCb:2025sgp supersedes previous LHCb:2014oms

        ////////////////////////////
        // Bdjpsieta'
        ////////////////////////////

        // Ratios of BRs

        // BR(Bd->J/psi eta')/BR(Bs->J/psi eta')
        meas.insert(pair<string, dato>("R_Bdjpsietap_Bsjpsietap", dato(1.33e-2, 0.12e-2, 0.05e-2, 0.04e-2))); // LHCb:2025sgp supersedes previous LHCb:2014oms

        // BR(Bd->J/psi eta')/BR(Bd->J/psi eta)
        meas.insert(pair<string, dato>("R_Bdjpsietap_Bdjpsieta", dato(0.48, 0.06, 0.02, 0.01))); // LHCb:2025sgp supersedes previous LHCb:2014oms

        ////////////////////////////
        // Bpjpsikp
        ////////////////////////////

        // BR measurements
        data.push_back(dato(10.32e-4, 0.07e-4, 0.24e-4)); // BELLE:2019xld
        data.push_back(dato(9.4e-4, 0.7e-4, 0.8e-4));     // Belle:2019avj
        data.push_back(dato(8.9e-4, 0.6e-4, 0.5e-4));     // Belle:2017psv
        data.push_back(dato(8.1e-4, 1.3e-4, 0.7e-4));     // BaBar:2005pcw
        data.push_back(dato(10.61e-4, 0.15e-4, 0.48e-4)); // BaBar:2004htr
        data.push_back(dato(10.4e-4, 1.1e-4, 0.1e-4));    // BaBar:2005sdl
        data.push_back(dato(10.2e-4, 0.8e-4, 0.7e-4));    // CLEO:1997ilq
        data.push_back(dato(9.24e-4, 3.04e-4, 0.05e-4));  // CLEO:1991roe
        data.push_back(dato(8.09e-4, 3.50e-4, 0.04e-4));  // ARGUS:1990jet

        pdgaverage.setData(data);
        pdgaverage.setName("BRBpjpsikp");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // CP asymmetry

        // ACPBpjpsikp
        data.push_back(dato(0.09e-2, 0.27e-2, 0.07e-2)); // LHCb:2017joy
        data.push_back(dato(5.9e-3, 3.6e-3, 0.7e-3));    // D0:2013mrm
        data.push_back(dato(-7.6e-3, 5.0e-3, 2.2e-3));   // Belle:2010zqr
        data.push_back(dato(90.e-3, 70.e-3, 20.e-3));    // Belle:2007oni
        data.push_back(dato(30.e-3, 15.e-3, 6.e-3));     // BaBar:2004htr
        data.push_back(dato(18.e-3, 43.e-3, 4.e-3));     // CLEO:2000oig

        pdgaverage.setData(data);
        pdgaverage.setName("ACPBpjpsikp");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        /////////////////////////////
        // Bpjpsipp
        /////////////////////////////

        // BR measurements
        data.push_back(dato(3.8e-5, 0.6e-5, 0.3e-5)); // Belle:2002oex

        pdgaverage.setData(data);
        pdgaverage.setName("BRBpjpsipp");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // Ratios of BRs

        // R_Bpjpsipp_Bpjpsikp
        data.push_back(dato(3.846e-2, 0.018e-2, 0.018e-2)); // LHCb:2024exp
        data.push_back(dato(3.5e-2, 0.3e-2, 1.2e-2));       // ATLAS:2016rxw
        data.push_back(dato(4.86e-2, 0.82e-2, 0.15e-2));    // CDF:2007mkw
        data.push_back(dato(5.37e-2, 0.45e-2, 0.11e-2));    // BaBar:2004kla
        data.push_back(dato(5.1e-2, 1.8e-2, 0.1e-2));       // CDF:1996efe
        data.push_back(dato(5.2e-2, 2.4e-2));               // CLEO:1995zgs

        pdgaverage.setData(data);
        pdgaverage.setName("R_Bpjpsipp_Bpjpsikp");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // CP asymmetry

        // deltaA_Bpjpsipp_Bpjpsikp - Difference in ACP between pi and K modes
        meas.insert(pair<string, dato>("deltaA_Bpjpsipp_Bpjpsikp", dato(1.42e-2, 0.43e-2, 0.08e-2))); // LHCb:2024exp

        /////////////////////////////
        // Bsjpsip0
        /////////////////////////////

        // BR measurements

	    meas.insert(pair<string, dato>("BRBsjpsip0", dato(0., 1.2e-5 / 8.03 * 3.2))); // extrapolated from the upper limit in Belle:2023tdz
        }
        /////////////////////////////
        // Bsjpsik0b
        /////////////////////////////

        // BR measurements

        // BRBsjpsik0s
        meas.insert(pair<string, dato>("BRBsjpsik0s", dato(2.06e-5, 0.08e-5, 0.06e-5, 0.07e-5, 0.08e-5))); // LHCb:2021qbv

        // ACP measurments

        // Bsjpsik0s : C and S observables from LHCb:2015brj
	CorrData.push_back(dato(-0.08, 0.40, 0.08)); // LHCb:2015brj
        names.push_back("SBsjpsik0s");
        CorrData.push_back(dato(-0.28, 0.41, 0.08)); // LHCb:2015brj
        names.push_back("CBsjpsik0s");
        // Populate the correlation matrix
        CorrStat(0, 0) = 1.; //
        CorrStat(1, 1) = 1.;
        CorrStat(0, 1) = -0.06; // Correlation
        CorrStat(1, 0) = -0.06; // Symmetric part (same as Corr(0, 1))
        CorrSyst.ResizeTo(2, 2);
        CorrSyst.UnitMatrix(); // No systematic correlation available in the paper
        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bsjpsik0s_LHCb2015", CorrelatedGaussianObservables(CorrData, CorrStat, CorrSyst)));
        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bsjpsik0s_LHCb2015", names));
        CorrData.clear();
        names.clear();

        // Bsjpsik0s uses the same CMS release as Bdjpsik0s.
        CorrData.push_back(usePAS ? dato(-0.18, 0.23, 0.01) : dato(-0.16, 0.21, 0.01));
        names.push_back("CBsjpsik0s");
        CorrData.push_back(usePAS ? dato(0., 0.19) : dato(-0.06, 0.19, 0.01));
        names.push_back("SBsjpsik0s");

        // Populate the correlation matrix
        CorrStat(0, 0) = 1.;   // Variance for C
        CorrStat(1, 1) = 1.;   // Variance for S
        CorrStat(0, 1) = CorrStat(1, 0) = usePAS ? 0.03 : 0.04;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bsjpsik0s_CMS2026", withDiagonalSystematics(CorrData, CorrStat)));
        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bsjpsik0s_CMS2026", names));
        CorrData.clear();
        names.clear();

        if (!flagMinimal) {
        /////////////////////////////
        // Bsjpsieta
        /////////////////////////////

        // BR measurements

        // BRBsjpsieta
        meas.insert(pair<string, dato>("BRBsjpsieta", dato(5.27e-4, 0.50e-4, 0.25e-4, 0.97e-4))); // Chang:2012gnb with symmetrized errors

        // Ratios of BRs

        meas.insert(pair<string, dato>("R_Bsjpsieta_Bsjpsiphi", dato(4.50e-1, 0.14e-1, 0.16e-1, 0.13e-1))); // LHCb:2025sgp

        /////////////////////////////
        // Bsjpsietap
        /////////////////////////////

        // BR ratio measurements

        // R_Bsjpsietap_Bsjpsieta
        data.push_back(dato(0.80, 0.02, 0.02, 0.01)); // LHCb:2025sgp
        data.push_back(dato(0.73, 0.14, 0.02));       // Chang:2012gnb

        pdgaverage.setData(data);
        pdgaverage.setName("R_Bsjpsietap_Bsjpsieta");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();
        }
    }
    if (BJPSIP || BJPSIV)
    {

        // R_Bsjpsietap_Bsjpsiphi
        meas.insert(pair<string, dato>("R_Bsjpsietap_Bsjpsiphi", dato(0.370, 0.013, 0.018, 0.011))); // LHCb:2025sgp
    }

    if (BJPSIV)
    {
        /////////////////////////////
        // Bsjpsiphi
        /////////////////////////////

        // BRBsjpsiphi measurements
        data.push_back(dato(1.018e-3, 0.032e-3, 0.037e-3)); // LHCb:2021qbv
        data.push_back(dato(1.25e-3, 0.07e-3, 0.23e-3));    // Belle:2013sdi
        data.push_back(dato(1.5e-3, 0.5e-3, 0.1e-3));       // CDF:1996ivk

        pdgaverage.setData(data);
        pdgaverage.setName("BRBsjpsiphi");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();
    

        // Correlated data sets for polarization fractions and CP asymmetries

        // LHCb:2023sim (Run 1+2 combined)

        CorrData.push_back(dato(-0.044, 0.020).asAngle()); // phi_s
        names.push_back("phis_Bsjpsiphi");
        CorrData.push_back(dato(0.990, 0.010)); // lambda
        names.push_back("lambda_Bsjpsiphi");
        CorrData.push_back(dato(0.2471, 0.0032)); // f_perp
        names.push_back("f_perp_Bsjpsiphi");
        CorrData.push_back(dato(0.5175, 0.0035)); // f_0
        names.push_back("f_0_Bsjpsiphi");
        CorrData.push_back(dato(2.924, 0.076).asAngle()); // delta_perp - delta_0
        names.push_back("delta_perp_Bsjpsiphi");
        CorrData.push_back(dato(3.150, 0.062).asAngle()); // delta_paral - delta_0
        names.push_back("delta_paral_Bsjpsiphi");

        // Populate the correlation matrix
        TMatrixDSym CorrPhis(6);
        CorrPhis(0, 0) = 1.;
        CorrPhis(0, 1) = CorrPhis(1, 0) = -0.01;
        CorrPhis(0, 2) = CorrPhis(2, 0) = -0.01;
        CorrPhis(0, 3) = CorrPhis(3, 0) = -0.01;
        CorrPhis(0, 4) = CorrPhis(4, 0) = 0.04;
        CorrPhis(0, 5) = CorrPhis(5, 0) = 0.01;
        CorrPhis(1, 1) = 1.;
        CorrPhis(1, 2) = CorrPhis(2, 1) = 0.0;
        CorrPhis(1, 3) = CorrPhis(3, 1) = 0.01;
        CorrPhis(1, 4) = CorrPhis(4, 1) = -0.12;
        CorrPhis(1, 5) = CorrPhis(5, 1) = -0.03;
        CorrPhis(2, 2) = 1.;
        CorrPhis(2, 3) = CorrPhis(3, 2) = -0.17;
        CorrPhis(2, 4) = CorrPhis(4, 2) = -0.01;
        CorrPhis(2, 5) = CorrPhis(5, 2) = -0.04;
        CorrPhis(3, 3) = 1.;
        CorrPhis(3, 4) = CorrPhis(4, 3) = 0.0;
        CorrPhis(3, 5) = CorrPhis(5, 3) = 0.01;
        CorrPhis(4, 4) = 1.;
        CorrPhis(4, 5) = CorrPhis(5, 4) = 0.2;
        CorrPhis(5, 5) = 1.;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("Bsjpsiphi_LHCb2023sim", CorrelatedGaussianObservables(CorrData, CorrPhis)));
        corrmeas_channels.insert(pair<string, vector<string>>("Bsjpsiphi_LHCb2023sim", names));
        CorrData.clear();
        names.clear();

        // CMS:2024znt (Run 1+2 combined)

        CorrData.push_back(dato(-0.074, 0.023).asAngle()); // phi_s
        names.push_back("phis_Bsjpsiphi");
        CorrData.push_back(dato(1.011, 0.019)); // lambda
        names.push_back("lambda_Bsjpsiphi");
        CorrData.push_back(dato(0.5273, 0.0044)); // f_0
        names.push_back("f_0_Bsjpsiphi");
        CorrData.push_back(dato(0.2417, 0.0036)); // f_perp
        names.push_back("f_perp_Bsjpsiphi");
        CorrData.push_back(dato(3.152, 0.077).asAngle()); // delta_paral - delta_0
        names.push_back("delta_paral_Bsjpsiphi");
        CorrData.push_back(dato(2.940, 0.098).asAngle()); // delta_perp - delta_0
        names.push_back("delta_perp_Bsjpsiphi");

        // Populate the correlation matrix
        CorrPhis(0, 0) = 1.;
        CorrPhis(0, 1) = CorrPhis(1, 0) = 0.08;
        CorrPhis(0, 2) = CorrPhis(2, 0) = -0.03;
        CorrPhis(0, 3) = CorrPhis(3, 0) = 0.06;
        CorrPhis(0, 4) = CorrPhis(4, 0) = 0.00;
        CorrPhis(0, 5) = CorrPhis(5, 0) = -0.12;
        CorrPhis(1, 1) = 1.;
        CorrPhis(1, 2) = CorrPhis(2, 1) = -0.09;
        CorrPhis(1, 3) = CorrPhis(3, 1) = 0.07;
        CorrPhis(1, 4) = CorrPhis(4, 1) = -0.29;
        CorrPhis(1, 5) = CorrPhis(5, 1) = -0.40;
        CorrPhis(2, 2) = 1.;
        CorrPhis(2, 3) = CorrPhis(3, 2) = -0.69;
        CorrPhis(2, 4) = CorrPhis(4, 2) = 0.0;
        CorrPhis(2, 5) = CorrPhis(5, 2) = 0.02;
        CorrPhis(3, 3) = 1.;
        CorrPhis(3, 4) = CorrPhis(4, 3) = -0.03;
        CorrPhis(3, 5) = CorrPhis(5, 3) = 0.04;
        CorrPhis(4, 4) = 1.;
        CorrPhis(4, 5) = CorrPhis(5, 4) = 0.43;
        CorrPhis(5, 5) = 1.;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("Bsjpsiphi_CMS2024znt", CorrelatedGaussianObservables(CorrData, CorrPhis)));
        corrmeas_channels.insert(pair<string, vector<string>>("Bsjpsiphi_CMS2024znt", names));
        CorrData.clear();
        names.clear();

        // ATLAS:2020lbz, combined solution (b): values from Table 9, total correlations from Table 11.
        TMatrixDSym Corr5(5);

        CorrData.push_back(dato(-0.087, 0.036, 0.021).asAngle()); // phi_s
        names.push_back("phis_Bsjpsiphi");
        CorrData.push_back(dato(0.2218, 0.0017, 0.0021)); // f_paral
        names.push_back("f_paral_Bsjpsiphi");
        CorrData.push_back(dato(0.5152, 0.0012, 0.0034)); // f_0
        names.push_back("f_0_Bsjpsiphi");
        CorrData.push_back(dato(3.03, 0.10, 0.05).asAngle()); // delta_perp - delta_0
        names.push_back("delta_perp_Bsjpsiphi");
        CorrData.push_back(dato(2.95, 0.05, 0.09).asAngle()); // delta_par - delta_0
        names.push_back("delta_paral_Bsjpsiphi");
        Corr5(1, 1) = Corr5(0, 0) = Corr5(2, 2) = Corr5(3, 3) = Corr5(4, 4) = 1.;
        Corr5(1, 0) = Corr5(0, 1) = -0.003;
        Corr5(2, 0) = Corr5(0, 2) = 0.001;
        Corr5(3, 0) = Corr5(0, 3) = 0.004;
        Corr5(4, 0) = Corr5(0, 4) = 0.002;
        Corr5(1, 2) = Corr5(2, 1) = -0.071;
        Corr5(1, 3) = Corr5(3, 1) = -0.053;
        Corr5(1, 4) = Corr5(4, 1) = -0.132;
        Corr5(2, 3) = Corr5(3, 2) = 0.004;
        Corr5(2, 4) = Corr5(4, 2) = 0.012;
        Corr5(3, 4) = Corr5(4, 3) = 0.098;

        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("phi_Bsjpsiphi_ATLAS2020B", CorrelatedGaussianObservables(CorrData, Corr5)));
        corrmeas_channels.insert(pair<string, vector<string>>("phi_Bsjpsiphi_ATLAS2020B", names));
        names.clear();
        CorrData.clear();

        /////////////////////////////
        // Bsjpsiom
        /////////////////////////////

        // Nothing yet measured

        /////////////////////////////
        // Bsjpsikbst
        /////////////////////////////

        // BR measurement

        meas.insert(pair<string, dato>("BRBsjpsikbst0", dato(4.13e-5, 0.12e-5, 0.07e-5, 0.14e-5, 0.45e-5))); // LHCb:2013lka

        // Angular analysis measurements: polarization fractions and CP asymmetries
        // LHCb:2025vrr Run 2, Table 3 values and errors, Table 5 statistical correlations.
        // No corresponding full matrix is published for the combined Run 1+2 result.

        TMatrixDSym CorrBsjpsikbst(7);
        CorrData.push_back(dato(0.014, 0.029, 0.007)); // A_CP_0
        names.push_back("ACP_0_Bsjpsikbst0");
        CorrData.push_back(dato(-0.055, 0.065, 0.007)); // A_CP_paral
        names.push_back("ACP_paral_Bsjpsikbst0");
        CorrData.push_back(dato(0.060, 0.057, 0.016)); // A_CP_perp
        names.push_back("ACP_perp_Bsjpsikbst0");
        CorrData.push_back(dato(-2.879, 0.085, 0.018).asAngle()); // delta_paral - delta_0
        names.push_back("delta_paral_Bsjpsikbst0");
        CorrData.push_back(dato(M_PI-0.057, 0.065, 0.018).asAngle()); // delta_perp - delta_0
        names.push_back("delta_perp_Bsjpsikbst0");
        CorrData.push_back(dato(0.534, 0.012, 0.009)); // f_0
        names.push_back("f_0_Bsjpsikbst0");
        CorrData.push_back(dato(0.211, 0.014, 0.005)); // f_paral
        names.push_back("f_paral_Bsjpsikbst0");

        // Populate the correlation matrix
        CorrBsjpsikbst(0, 0) = 1.;
        CorrBsjpsikbst(0, 1) = CorrBsjpsikbst(1, 0) = -0.16;
        CorrBsjpsikbst(0, 2) = CorrBsjpsikbst(2, 0) = -0.08;
        CorrBsjpsikbst(0, 3) = CorrBsjpsikbst(3, 0) = - 0.01;
        CorrBsjpsikbst(0, 4) = CorrBsjpsikbst(4, 0) = - 0.02;
        CorrBsjpsikbst(0, 5) = CorrBsjpsikbst(5, 0) = 0.01;
        CorrBsjpsikbst(0, 6) = CorrBsjpsikbst(6, 0) = -0.01;
        CorrBsjpsikbst(1, 1) = 1.;
        CorrBsjpsikbst(1, 2) = CorrBsjpsikbst(2, 1) = -0.57;
        CorrBsjpsikbst(1, 3) = CorrBsjpsikbst(3, 1) =  0.03;
        CorrBsjpsikbst(1, 4) = CorrBsjpsikbst(4, 1) =  0.04;
        CorrBsjpsikbst(1, 5) = CorrBsjpsikbst(5, 1) = -0.01;
        CorrBsjpsikbst(1, 6) = CorrBsjpsikbst(6, 1) = 0.01;
        CorrBsjpsikbst(2, 2) = 1.;
        CorrBsjpsikbst(2, 3) = CorrBsjpsikbst(3, 2) = - 0.01;
        CorrBsjpsikbst(2, 4) = CorrBsjpsikbst(4, 2) = - 0.02;
        CorrBsjpsikbst(2, 5) = CorrBsjpsikbst(5, 2) = 0.01;
        CorrBsjpsikbst(2, 6) = CorrBsjpsikbst(6, 2) = 0.04;
        CorrBsjpsikbst(3, 3) = 1.;
        CorrBsjpsikbst(3, 4) = CorrBsjpsikbst(4, 3) = 0.69; // Reflecting both phases leaves their mutual correlation unchanged.
        CorrBsjpsikbst(3, 5) = CorrBsjpsikbst(5, 3) = 0.09;
        CorrBsjpsikbst(3, 6) = CorrBsjpsikbst(6, 3) = - 0.05;
        CorrBsjpsikbst(4, 4) = 1.;
        CorrBsjpsikbst(4, 5) = CorrBsjpsikbst(5, 4) = 0.03;
        CorrBsjpsikbst(4, 6) = CorrBsjpsikbst(6, 4) = - 0.0;
        CorrBsjpsikbst(5, 5) = 1.;
        CorrBsjpsikbst(5, 6) = CorrBsjpsikbst(6, 5) = -0.44;
        CorrBsjpsikbst(6, 6) = 1.;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("Bsjpsikbst0_LHCb2025", withDiagonalSystematics(CorrData, CorrBsjpsikbst)));
        corrmeas_channels.insert(pair<string, vector<string>>("Bsjpsikbst0_LHCb2025", names));
        CorrData.clear();
        names.clear();

        /////////////////////////////
        // Bsjpsirho
        /////////////////////////////

        // No data available yet

        /////////////////////////////
        // Bdjpsiom
        ///////////////////////////

        // BRBdjpsiom

        meas.insert(pair<string, dato>("BRBdjpsiom", dato(2.16e-5, 0.30e-5, 0.14e-5))); // Belle-II:2024fgp

        // Ratios of BRs
        //  R_Bdjpsiom_Bdjpsirho from LHCb:2012cw
        meas.insert(pair<string, dato>("R_Bdjpsiom_Bdjpsirho0", dato(0.86, 0.19, 0.10))); // LHCb:2012cw

        
        /////////////////////////////
        // Bdjpsikst0
        /////////////////////////////

        // BRBdjpsikst0
        data.push_back(dato(1.19e-3, 0.01e-3, 0.08e-3));    // Belle:2014nuw
        data.push_back(dato(1.335e-3, 0.215e-3, 0.02e-3));  // BaBar:2007esv
        data.push_back(dato(1.309e-3, 0.026e-3, 0.077e-3)); // BaBar:2004htr
        data.push_back(dato(1.29e-3, 0.05e-3, 0.13e-3));    // Belle:2002otd
        data.push_back(dato(1.74e-3, 0.20e-3, 0.18e-3));    // CDF:1998tqc
        data.push_back(dato(1.32e-3, 0.17e-3, 0.17e-3));    // CLEO:1997ilq
        data.push_back(dato(1.27e-3, 0.65e-3, 0.01e-3));    // CLEO:1991roe
        data.push_back(dato(1.27e-3, 0.60e-3, 0.01e-3));    // ARGUS:1990jet
        data.push_back(dato(4.04e-3, 1.81e-3, 0.02e-3));    // CLEO:1987iba

        pdgaverage.setData(data);
        pdgaverage.setName("BRBdjpsikst0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // Angular integrated time-dependent CP asymmetry measurements
        meas.insert(pair<string, dato>("SBdjpsikst0", dato(0.601, 0.239, 0.087))); // BaBar:2009byl
        meas.insert(pair<string, dato>("CBdjpsikst0", dato(0.025, 0.083, 0.054))); // BaBar:2009byl

        // polarization

        // f_0 Bdjpsikst0
        data.push_back(dato(0.587, 0.011));        // D0:2008nly
        data.push_back(dato(0.556, 0.009, 0.010)); // BaBar:2007rbr
        data.push_back(dato(0.562, 0.026, 0.018)); // CDF:2004dxr
        data.push_back(dato(0.574, 0.012, 0.009)); // Belle:2005qtf
        data.push_back(dato(0.59, 0.06, 0.01));    // CDF:2000edf
        data.push_back(dato(0.52, 0.07, 0.04));    // CLEO:1997ilq
        data.push_back(dato(0.65, 0.10, 0.04));    // CDF:1995kwt
        data.push_back(dato(0.97, 0.16, 0.15));    // ARGUS:1994rms

        pdgaverage.setData(data);
        pdgaverage.setName("f_0_Bdjpsikst0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // f_paral Bdjpsikst0
        data.push_back(dato(0.230, 0.013, 0.025)); // D0:2008nly
        data.push_back(dato(0.211, 0.010, 0.006)); // BaBar:2007rbr

        pdgaverage.setData(data);
        pdgaverage.setName("f_paral_Bdjpsikst0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // f_perp Bdjpsikst0
        data.push_back(dato(0.233, 0.010, 0.005)); // BaBar:2007rbr
        data.push_back(dato(0.215, 0.032, 0.006)); // CDF:2004dxr
        data.push_back(dato(0.195, 0.012, 0.008)); // Belle:2005qtf

        pdgaverage.setData(data);
        pdgaverage.setName("f_perp_Bdjpsikst0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // delta_paral Bdjpsikst0
        data.push_back(dato(-2.69, 0.08, 0.11)); // D0:2008nly
        data.push_back(dato(-2.93, 0.08, 0.04)); // BaBar:2007rbr

        pdgaverage.setData(data);
        pdgaverage.setName("delta_paral_Bdjpsikst0");
        pdgaverage.setIsAngle(true);
        pdgaverage.CalculateAverage();
        pdgaverage.setIsAngle(false);

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // delta_perp Bdjpsikst0
        data.push_back(dato(3.21, 0.06, 0.06)); // D0:2008nly
        data.push_back(dato(2.91, 0.05, 0.03)); // BaBar:2007rbr

        pdgaverage.setData(data);
        pdgaverage.setName("delta_perp_Bdjpsikst0");
        pdgaverage.setIsAngle(true);
        pdgaverage.CalculateAverage();
        pdgaverage.setIsAngle(false);

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // LHCb:2013vga, Table 4 values and errors, Table 6 fit correlations.

        TMatrixDSym CorrBdjpsikst0(4);
        CorrData.push_back(dato(0.227, 0.004, 0.011)); // f_paral
        names.push_back("f_paral_Bdjpsikst0");
        CorrData.push_back(dato(0.201, 0.004, 0.008)); // f_perp
        names.push_back("f_perp_Bdjpsikst0");
        CorrData.push_back(dato(bdKstarParallelCenter, 0.02, 0.03).asAngle()); // delta_paral - delta_0
        names.push_back("delta_paral_Bdjpsikst0");
        CorrData.push_back(dato(bdKstarPerpendicularCenter, 0.02, 0.02).asAngle()); // delta_perp - delta_0
        names.push_back("delta_perp_Bdjpsikst0");

        // Populate the correlation matrix
        CorrBdjpsikst0(0, 0) = 1.;
        CorrBdjpsikst0(0, 1) = CorrBdjpsikst0(1, 0) = -0.70;
        CorrBdjpsikst0(0, 2) = CorrBdjpsikst0(2, 0) = 0.12;
        CorrBdjpsikst0(0, 3) = CorrBdjpsikst0(3, 0) = 0.04;
        CorrBdjpsikst0(1, 1) = 1.;
        CorrBdjpsikst0(1, 2) = CorrBdjpsikst0(2, 1) = -0.14;
        CorrBdjpsikst0(1, 3) = CorrBdjpsikst0(3, 1) = -0.01;
        CorrBdjpsikst0(2, 2) = 1.;
        CorrBdjpsikst0(2, 3) = CorrBdjpsikst0(3, 2) = 0.64;
        CorrBdjpsikst0(3, 3) = 1.;
        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("Bdjpsikst0_LHCb2013", withDiagonalSystematics(CorrData, CorrBdjpsikst0)));
        corrmeas_channels.insert(pair<string, vector<string>>("Bdjpsikst0_LHCb2013", names));
        CorrData.clear();
        names.clear();

        // CP asymmetries from LHCb:2013vga
        meas.insert(pair<string, dato>("ACP_fparal_Bdjpsikst0", dato(-0.011, 0.016, 0.005)));      // LHCb:2013vga
        meas.insert(pair<string, dato>("ACP_fperp_Bdjpsikst0", dato(0.032, 0.018, 0.003)));        // LHCb:2013vga
	    meas.insert(pair<string, dato>("ACP_delta_paral_Bdjpsikst0", dato(0.003, 0.007, 0.002))); // LHCb:2013vga
        meas.insert(pair<string, dato>("ACP_delta_perp_Bdjpsikst0", dato(0.003, 0.005, 0.001)));   // LHCb:2013vga


        /////////////////////////////
        // Bdjpsirho0
        /////////////////////////////

        // BRBdjpsirho0
        data.push_back(dato(2.515e-5, 0.10e-5, 0.165e-5)); // LHCb:2014vbo
        data.push_back(dato(2.7e-5, 0.3e-5, 0.2e-5));      // BaBar:2007yvx

        pdgaverage.setData(data);
        pdgaverage.setName("BRBdjpsirho0");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // LHCb:2014xpr Run 1, Fit 2. Keep the ordering of the rho submatrix in Table 3.

        CorrData.push_back(dato(-0.047, 0.034, 0.011)); // Alpha_0
        names.push_back("alpha_CP_0_Bdjpsirho0");
        CorrData.push_back(dato(0.020, 0.109, 0.018)); // Alpha_perp
        names.push_back("alpha_CP_perp_Bdjpsirho0");
        CorrData.push_back(dato(-0.060, 0.060, 0.007)); // Alpha_paral
        names.push_back("alpha_CP_paral_Bdjpsirho0");
        CorrData.push_back(dato(-3.3 / 180. * M_PI, 7.2 / 180. * M_PI, 1.7 / 180. * M_PI).asAngle()); // 2beta_perp - 2beta_0
        names.push_back("delta2beta_perp_Bdjpsirho0");
        CorrData.push_back(dato(-0.5 / 180. * M_PI, 6.5 / 180. * M_PI, 1.6 / 180. * M_PI).asAngle()); // 2beta_paral - 2beta_0
        names.push_back("delta2beta_paral_Bdjpsirho0");
        CorrData.push_back(dato(42.1 / 180. * M_PI, 10.2 / 180. * M_PI, 5.0 / 180. * M_PI).asAngle()); // 2beta_0
        names.push_back("2beta_0_Bdjpsirho0");
        // Populate the correlation matrix
        TMatrixDSym CorrBdjpsirh(6);

        CorrBdjpsirh(0, 0) = 1.;
        CorrBdjpsirh(0, 1) = CorrBdjpsirh(1, 0) = 0.03;
        CorrBdjpsirh(0, 2) = CorrBdjpsirh(2, 0) = 0.16;
        CorrBdjpsirh(0, 3) = CorrBdjpsirh(3, 0) = 0.22;
        CorrBdjpsirh(0, 4) = CorrBdjpsirh(4, 0) = 0.16;
        CorrBdjpsirh(0, 5) = CorrBdjpsirh(5, 0) = -0.11;
        CorrBdjpsirh(1, 1) = 1.;
        CorrBdjpsirh(1, 2) = CorrBdjpsirh(2, 1) = -0.21;
        CorrBdjpsirh(1, 3) = CorrBdjpsirh(3, 1) = 0.59;
        CorrBdjpsirh(1, 4) = CorrBdjpsirh(4, 1) = -0.07;
        CorrBdjpsirh(1, 5) = CorrBdjpsirh(5, 1) = 0.1;
        CorrBdjpsirh(2, 2) = 1.;
        CorrBdjpsirh(2, 3) = CorrBdjpsirh(3, 2) = -0.04;
        CorrBdjpsirh(2, 4) = CorrBdjpsirh(4, 2) = -0.25;
        CorrBdjpsirh(2, 5) = CorrBdjpsirh(5, 2) = -0.09;
        CorrBdjpsirh(3, 3) = 1.;
        CorrBdjpsirh(3, 4) = CorrBdjpsirh(4, 3) = 0.39;
        CorrBdjpsirh(3, 5) = CorrBdjpsirh(5, 3) = -0.08;
        CorrBdjpsirh(4, 4) = 1.;
        CorrBdjpsirh(4, 5) = CorrBdjpsirh(5, 4) = -0.1;
        CorrBdjpsirh(5, 5) = 1.;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("Bdjpsirh_LHCb2014xpr", withDiagonalSystematics(CorrData, CorrBdjpsirh)));
        corrmeas_channels.insert(pair<string, vector<string>>("Bdjpsirh_LHCb2014xpr", names));
        CorrData.clear();
        names.clear();

        // LHCb:2026pbn Run 2 (final), Table 1 errors and Table 4 statistical correlations.

        CorrData.push_back(dato(0.706, 0.086, 0.070).asAngle()); // 2beta_0
        names.push_back("2beta_0_Bdjpsirho0");
        CorrData.push_back(dato(0.674, 0.097, 0.053).asAngle()); // 2beta_paral
        names.push_back("2beta_paral_Bdjpsirho0");
        CorrData.push_back(dato(0.696, 0.096, 0.066).asAngle()); // 2beta_perp
        names.push_back("2beta_perp_Bdjpsirho0");
        CorrData.push_back(dato(1.004, 0.045, 0.056)); // Lambda_0
        names.push_back("lambda_0_Bdjpsirho0");
        CorrData.push_back(dato(0.996, 0.072, 0.068)); // Lambda_paral
        names.push_back("lambda_paral_Bdjpsirho0");
        CorrData.push_back(dato(1.203, 0.154, 0.080)); // Lambda_perp
        names.push_back("lambda_perp_Bdjpsirho0");
        // Populate the correlation matrix
        TMatrixDSym CorrBdjpsirh_pbn(6);

        CorrBdjpsirh_pbn(0, 0) = 1.;
        CorrBdjpsirh_pbn(0, 1) = CorrBdjpsirh_pbn(1, 0) = 0.784;
        CorrBdjpsirh_pbn(0, 2) = CorrBdjpsirh_pbn(2, 0) = 0.767;
        CorrBdjpsirh_pbn(0, 3) = CorrBdjpsirh_pbn(3, 0) = 0.311;
        CorrBdjpsirh_pbn(0, 4) = CorrBdjpsirh_pbn(4, 0) = -0.021;
        CorrBdjpsirh_pbn(0, 5) = CorrBdjpsirh_pbn(5, 0) = 0.027;
        CorrBdjpsirh_pbn(1, 1) = 1.;
        CorrBdjpsirh_pbn(1, 2) = CorrBdjpsirh_pbn(2, 1) = 0.830;
        CorrBdjpsirh_pbn(1, 3) = CorrBdjpsirh_pbn(3, 1) = 0.094;
        CorrBdjpsirh_pbn(1, 4) = CorrBdjpsirh_pbn(4, 1) = 0.036;
        CorrBdjpsirh_pbn(1, 5) = CorrBdjpsirh_pbn(5, 1) = -0.070;
        CorrBdjpsirh_pbn(2, 2) = 1.;
        CorrBdjpsirh_pbn(2, 3) = CorrBdjpsirh_pbn(3, 2) = 0.095;
        CorrBdjpsirh_pbn(2, 4) = CorrBdjpsirh_pbn(4, 2) = 0.108;
        CorrBdjpsirh_pbn(2, 5) = CorrBdjpsirh_pbn(5, 2) = -0.097;
        CorrBdjpsirh_pbn(3, 3) = 1.;
        CorrBdjpsirh_pbn(3, 4) = CorrBdjpsirh_pbn(4, 3) = -0.074;
        CorrBdjpsirh_pbn(3, 5) = CorrBdjpsirh_pbn(5, 3) = 0.105;
        CorrBdjpsirh_pbn(4, 4) = 1.;
        CorrBdjpsirh_pbn(4, 5) = CorrBdjpsirh_pbn(5, 4) = -0.388;
        CorrBdjpsirh_pbn(5, 5) = 1.;

        // Insert correlated data into corrmeas
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("Bdjpsirh_LHCb2026pbn", withDiagonalSystematics(CorrData, CorrBdjpsirh_pbn)));
        corrmeas_channels.insert(pair<string, vector<string>>("Bdjpsirh_LHCb2026pbn", names));
        CorrData.clear();
        names.clear();



        /////////////////////////////
        // BdJpsiphi
        /////////////////////////////

        // BRBdjpsiphi
        meas.insert(pair<string, dato>("BRBdjpsiphi", dato(6.8e-8, 3.0e-8, 0.9e-8))); // LHCb:2020xjm

        /////////////////////////////
        // Bpjpsikst
        /////////////////////////////

        // BRBpjpsikstp
        meas.insert(pair<string, dato>("BRBpjpsikstp", dato(1.43e-3, 0.08e-3))); // PDGlive 1/2025

        // polarization fractions from Belle:2005qtf
        meas.insert(pair<string, dato>("f_0_Bpjpsikstp", dato(0.604, 0.015, 0.018)));    // Belle:2005qtf
        meas.insert(pair<string, dato>("f_perp_Bpjpsikstp", dato(0.180, 0.014, 0.010))); // Belle:2005qtf
        // CP asymmetry from BaBar:2004htr
        meas.insert(pair<string, dato>("ACPBpjpsikstp", dato(0.048, 0.029, 0.016))); // BaBar:2004htr

        /////////////////////////////
        // Bpjpsirhop
        /////////////////////////////

        // BRBpjpsirhop
        data.push_back(dato(3.81e-5, 0.25e-5, 0.35e-5)); // LHCb:2018pil
        data.push_back(dato(5.0e-5, 0.7e-5, 0.31e-5));   // BaBar:2007yvx

        pdgaverage.setData(data);
        pdgaverage.setName("BRBpjpsirhop");
        pdgaverage.CalculateAverage();
        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // CP asymmetry

        data.push_back(dato(-0.045, 0.056, 0.008)); // LHCb:2018pil
        data.push_back(dato(-0.11, 0.12, 0.08));    // BaBar:2007yvx

        pdgaverage.setData(data);
        pdgaverage.setName("ACPBpjpsirhop");
        pdgaverage.CalculateAverage();
        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();
    }
    if (BDDb)
    {

        //----------------------------------------------------------------------
        // B→DD channels 
        //----------------------------------------------------------------------

        // BRBddpdm (Bd→D⁺D⁻)
        data.push_back(dato(2.12e-4, 0.16e-4, 0.18e-4)); // Belle:2012mef
        data.push_back(dato(1.97e-4, 0.20e-4, 0.20e-4)); // Belle:2007ebz
        data.push_back(dato(2.8e-4, 0.4e-4, 0.5e-4));    // BaBar:2006uih

        pdgaverage.setData(data);
        pdgaverage.setName("BRBddpdm");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // BRBsdspdsm (Bs→Ds⁺Ds⁻)
        data.push_back(dato(4.0e-3, 0.2e-3, 0.5e-3)); // LHCb:2013sad
        data.push_back(dato(5.9e-3, 1.0e-3, 1.3e-3)); // Belle:2012tsw
        data.push_back(dato(5.4e-3, 0.8e-3, 0.8e-3)); // CDF:2012xmd

        pdgaverage.setData(data);
        pdgaverage.setName("BRBsdspdsm");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // BRBpdpd0b (B⁺→D⁺D̄⁰)
        data.push_back(dato(3.85e-4, 0.31e-4, 0.38e-4)); // Belle:2008doh
        data.push_back(dato(3.8e-4, 0.6e-4, 0.5e-4));    // BaBar:2006uih

        pdgaverage.setData(data);
        pdgaverage.setName("BRBpdpd0b");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // BRBpdspd0b (B⁺→D⁺D̄⁰ₛ)
        data.push_back(dato(9.5e-3, 0.6e-3, 0.5e-3)); // Belle II, arXiv:2406.06277, Table 2
        data.push_back(dato(8.6e-3, 0.2e-3, 1.1e-3)); // LHCb:2013sad
        data.push_back(dato(9.5e-3, 2.0e-3, 0.8e-3)); // BaBar:2006jvx
        data.push_back(dato(9.8e-3, 2.6e-3, 0.9e-3)); // CLEO:1995psi
        data.push_back(dato(14e-3, 8e-3, 1e-3));      // ARGUS:1991xej
        data.push_back(dato(13e-3, 6e-3, 1e-3));      // CLEO:1990mqz

        pdgaverage.setData(data);
        pdgaverage.setName("BRBpdspd0b");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        // Additional measured DD branching fractions and ratios (no upper limits).
        // Keep the published values and the existing BR convention.
        // Treat the new inputs as independent, as for other scalar measurements;
        // shared experimental systematics are not reconstructed here.
        meas.insert(pair<string, dato>("BRBddspdm", dato(8.9e-3, 0.5e-3, 0.5e-3))); // Belle II:2406.06277, Table 2
        meas.insert(pair<string, dato>("R_Bsdpdm_Bddpdm", dato(1.08, 0.20, 0.10))); // LHCb:2013sad
        meas.insert(pair<string, dato>("R_Bsdpdsm_Bddspdm", dato(0.038, 0.004, 0.003))); // LHCb:1403.3606
        meas.insert(pair<string, dato>("R_Bsd0d0b_Bpdspd0b", dato(0.019, 0.003, 0.003))); // LHCb:2013sad
        // Do not add the two other LHCb:2013sad ratios: their derived BRs
        // are already included above.

        // ACPBpdpd0b (B⁺→D⁺D̄⁰)
        data.push_back(dato(0.00, 0.08, 0.02));  // Belle:2008doh
        data.push_back(dato(-0.13, 0.14, 0.02)); // BaBar:2006uih

        pdgaverage.setData(data);
        pdgaverage.setName("ACPBpdpd0b");
        pdgaverage.CalculateAverage();

        meas.insert(pair<string, dato>(pdgaverage.getName(), dato(pdgaverage.getAverage(), pdgaverage.getUncertainty())));
        data.clear();

        //ACPBddspdm (B⁰→D_s⁺D⁻)
        meas.insert(pair<string, dato>("ACPBddspdm", dato(0.0009,0.0053,0.0040))); //LHCb:2603.28132
        //ACPBsdpdsm (Bs→D⁺D_s⁻)
        meas.insert(pair<string, dato>("ACPBsdpdsm", dato(0.103,0.053,0.010))); //LHCb:2603.28132

        //----------------------------------------------------------------------
        // B→DD Correlated CP measurements
        //----------------------------------------------------------------------

        // Bddpdm : C and S observables from LHCb:2024gkk (arXiv:2409.03009)
        CorrData.push_back(dato(0.128, 0.103, 0.010)); // C observable
        names.push_back("C_Bddpdm");
        CorrData.push_back(dato(0.552, 0.100, 0.010)); // S observable
        names.push_back("S_Bddpdm");

        CorrStat(0, 0) = 1.;
        CorrStat(1, 1) = 1.;
        CorrStat(0, 1) = -0.472; // Correlation between C and S
        CorrStat(1, 0) = -0.472;

        CorrSyst(0, 0) = 1.;
        CorrSyst(1, 1) = 1.;
        CorrSyst(0, 1) = 0.;
        CorrSyst(1, 0) = 0.;

        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("CS_Bddpdm_LHCb2024", CorrelatedGaussianObservables(CorrData, CorrStat, CorrSyst)));
        corrmeas_channels.insert(pair<string, vector<string>>("CS_Bddpdm_LHCb2024", names));
        names.clear();
        CorrData.clear();

        // LHCb:2024gkk, arXiv:2409.03009, Sec. 7: use the same Run 1+2
        // sample as before, but in the published (phi_s, |lambda|) coordinates.
        CorrData.push_back(dato(-0.055, 0.090, 0.021).asAngle()); // phi_s (rad)
        names.push_back("phis_Bsdspdsm");
        CorrData.push_back(dato(1.054, 0.099, 0.020)); // |lambda|
        names.push_back("lambda_Bsdspdsm");

        CorrStat.UnitMatrix();
        CorrStat(0, 1) = CorrStat(1, 0) = 0.005;
        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("PhiLambda_Bsdspdsm_LHCb2024", withDiagonalSystematics(CorrData, CorrStat)));
        corrmeas_channels.insert(pair<string, vector<string>>("PhiLambda_Bsdspdsm_LHCb2024", names));
        names.clear();
        CorrData.clear();

        // ACPBpdpd0b and ACPBpdspd0b from LHCb:2023wbb (correlated)
        dato Bpdpd0b_acp(2.5e-2, 1.0e-2, 0.4e-2, 0.3e-2);
        names.push_back("ACPBpdpd0b");
        dato Bpdspd0b_acp(0.5e-2, 0.2e-2, 0.5e-2, 0.3e-2);
        names.push_back("ACPBpdspd0b");

        CorrData.push_back(dato(Bpdpd0b_acp.getMean(), Bpdpd0b_acp.getSigma()));   // ACPBpdpd0b
        CorrData.push_back(dato(Bpdspd0b_acp.getMean(), Bpdspd0b_acp.getSigma())); // ACPBpdspd0b

        TMatrixDSym Corr_ACP_charged(2);
        Corr_ACP_charged(0, 0) = 1.0;
        Corr_ACP_charged(1, 1) = 1.0;
        Corr_ACP_charged(0, 1) = 0.386; // Correlation from LHCb:2023wbb
        Corr_ACP_charged(1, 0) = 0.386;

        corrmeas.insert(pair<string, CorrelatedGaussianObservables>("ACP_Bpdpd0b_Bpdspd0b_LHCb2023", CorrelatedGaussianObservables(CorrData, Corr_ACP_charged)));
        corrmeas_channels.insert(pair<string, vector<string>>("ACP_Bpdpd0b_Bpdspd0b_LHCb2023", names));
        names.clear();
        CorrData.clear();
    }
    cout << "All meas inserted" << endl;

    if (!fillHistograms) return;

    // Create histograms for all observables

    for (const auto &channel : channelNamesSU3)
    {
        // The BAT parameters are already the abs/arg (modulus/phase) of each amplitude,
        // so a single histogram per parameter suffices (no derived _abs/_arg needed).
        for (const auto &param : channelParameters[channel])
        {
            histos.createH1D(param, 500, 0.0, 0.0);
        }
    }

    for (const auto &channel : channels)
    {

        histos.createH1D("BR_" + channel, 500, 0.0, 0.0);

        auto parsedChannel = parseChannel(channel);

        if (parsedChannel.first == "Bp")
        {
            histos.createH1D("ACP_" + channel, 500, 0.0, 0.0);
        }
        else
        {

            histos.createH1D("C_" + channel, 500, 0.0, 0.0);

            histos.createH1D("S_" + channel, 500, 0.0, 0.0);
            histos.createH1D("DeltaS_" + channel, 500, 0.0, 0.0);
        }
    }

    for (const auto &corr_entry : corrmeas_channels)
    {
        const string &corr_name = corr_entry.first;
        const vector<string> &obs_names = corr_entry.second;

        for (const auto &obs_name : obs_names)
        {
            histos.createH1D(obs_name, 500, 0.0, 0.0);
            if (obs_name.find("S_") != string::npos || obs_name.find("phis") != string::npos || obs_name.find("2beta") != string::npos)
            {
                histos.createH1D("Delta" + obs_name, 500, 0.0, 0.0);
            }
        }
    }

    // LHCb:2013vga polarization CP asymmetries are individual measurements.
    if (flagBJPSIV)
    {
        for (const char* name : {"ACP_fparal_Bdjpsikst0", "ACP_fperp_Bdjpsikst0",
                                 "ACP_delta_paral_Bdjpsikst0", "ACP_delta_perp_Bdjpsikst0"})
            histos.createH1D(name, 500, 0.0, 0.0);
    }

    if (flagBDDb)
    {
        histos.createH1D("R_Bsdpdm_Bddpdm", 500, 0.0, 0.0);
        histos.createH1D("R_Bsdpdsm_Bddspdm", 500, 0.0, 0.0);
        histos.createH1D("R_Bsd0d0b_Bpdspd0b", 500, 0.0, 0.0);
    }

    histos.createH1D("2beta", 500, 0.0, 0.0);
    histos.createH1D("phis", 500, 0.0, 0.0);
    histos.createH1D("myphis", 500, 0.0, 0.0);
    histos.createH1D("myphid", 500, 0.0, 0.0);
    histos.createH1D("sin_myphid", 100, 0., 0.);

    histos.createH1D("LogLikelihood", 500, 0.0, 0.0);

    // Full |subleading / leading| hadronic amplitude ratio, for every channel
    // and, in the V sector, for every transversity.  Numerator and denominator
    // are complex sums evaluated at the SAME MCMC point: never combine
    // independently marginalized distributions of the component amplitudes.
    for (const auto &key : ratioKeys())
        histos.createH1D("FullPenguinRatio_" + key, 500, 0.0, 0.0);

    // Create histograms for SU3-breaking ratios (one per pair)
    for (const auto &p : su3Pairs) {
        histos.createH1D("SU3ratio_" + p.first + "_vs_" + p.second, 500, 0., 0.);
    }
}



//---------------------------------------------------------------

void goldenmodesB_indSU3::DefineParameters(const string &channel)
{
    double limit1 = 0.;

    // We take as reference channels the golden ones: B→J/ψK0, Bs→J/ψφ, Bs->Ds+Ds-
    // We choose the dominant amplitude of the reference channels to be real and positive

    if (channel == "Bdjpsik0")
    {
        vector<string> params = {
            "E2t_ccsd_BJPSIP_abs",
            "E2t_ccsd_BJPSIP_arg",
            "G2t_scd_BJPSIP_abs",
            "G2t_scd_BJPSIP_arg",
        };
        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccsd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccsd_BJPSIP_arg", 0., 0.);
        addAmplitudeParameter("G2t_scd_BJPSIP_abs", 0., 5.);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("G2t_scd_BJPSIP_arg", -M_PI, M_PI);
        }
        else if (flagPositiveG2tP)
        {
            addAmplitudeParameter("G2t_scd_BJPSIP_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("G2t_scd_BJPSIP_arg", M_PI/2., 3.*M_PI/2.);
        }
//        addAmplitudeParameter("G2t_scd_BJPSIP_arg", -M_PI, M_PI);
    }
    else if (channel == "Bdjpsip0")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIP_abs",
            "E2t_ccdd_BJPSIP_arg",
            "dP4EW_ucd_BPJPSI_abs",
            "dP4EW_ucd_BPJPSI_arg",
            "EA2_ddcd_BPJPSI_abs",
            "EA2_ddcd_BPJPSI_arg",
            "G2t_dcd_BJPSIP_abs",
            "G2t_dcd_BJPSIP_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("dP4EW_ucd_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        registerEWP("dP4EW_ucd_BPJPSI");
        addAmplitudeParameter("dP4EW_ucd_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcd_BPJPSI_abs", 0., 4.);
        addAmplitudeParameter("EA2_ddcd_BPJPSI_arg", -M_PI, M_PI);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("E2t_ccdd_BJPSIP_abs", 0., 4.);
        }
        else if (flagSmallE2tP)
        {
            addAmplitudeParameter("E2t_ccdd_BJPSIP_abs", 0., 0.75);
        }
        else
        {
            addAmplitudeParameter("E2t_ccdd_BJPSIP_abs", 0.75, 4.);
        }
        addAmplitudeParameter("E2t_ccdd_BJPSIP_arg", 0., 0.);
        addSU3Pair("E2t_ccdd_BJPSIP", "E2t_ccsd_BJPSIP");
        addAmplitudeParameter("G2t_dcd_BJPSIP_abs", 0., 4.);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("G2t_dcd_BJPSIP_arg", -M_PI, M_PI);
        }
        else if (flagPositiveG2tP)
        {
            addAmplitudeParameter("G2t_dcd_BJPSIP_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("G2t_dcd_BJPSIP_arg", M_PI/2., 3.*M_PI/2.);
        }
        addSU3Pair("G2t_dcd_BJPSIP", "G2t_scd_BJPSIP");
    }
    else if (channel == "Bdjpsieta8")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIP_abs",
            "E2t_ccdd_BJPSIP_arg",
            "dP4EW_ucd_BPJPSI_abs",
            "dP4EW_ucd_BPJPSI_arg",
            "EA2t_ccdd_BJPSIP_abs",
            "EA2t_ccdd_BJPSIP_arg",
            "EA2t_ccsd_BJPSIP_abs",
            "EA2t_ccsd_BJPSIP_arg",
            "EA2_ddcd_BPJPSI_abs",
            "EA2_ddcd_BPJPSI_arg",
            "G2t_dcd_BJPSIP_abs",
            "G2t_dcd_BJPSIP_arg",
            "G4t_cdd_BJPSIP_abs",
            "G4t_cdd_BJPSIP_arg",
            "G4t_csd_BJPSIP_abs",
            "G4t_csd_BJPSIP_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccdd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccdd_BJPSIP_arg", 0., 0.);
        addAmplitudeParameter("dP4EW_ucd_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        registerEWP("dP4EW_ucd_BPJPSI");
        addAmplitudeParameter("dP4EW_ucd_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccdd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("EA2t_ccdd_BJPSIP_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2t_ccsd_BJPSIP_abs", 0., 7.);
        addAmplitudeParameter("EA2t_ccsd_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("EA2t_ccsd_BJPSIP", "EA2t_ccdd_BJPSIP");
        addAmplitudeParameter("EA2_ddcd_BPJPSI_abs", 0., 4.);
        addAmplitudeParameter("EA2_ddcd_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIP_abs", 0., 3.);
        addAmplitudeParameter("G2t_dcd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_cdd_BJPSIP_abs", 0., 4.);
        // if(flagPositiveG2tP)
        // {
        //     addAmplitudeParameter("G4t_cdd_BJPSIP_arg", -M_PI, M_PI);
        // }
        // else
        // {
        //     addAmplitudeParameter("G4t_cdd_BJPSIP_arg", -M_PI/2., M_PI/2.);
        // }
        addAmplitudeParameter("G4t_cdd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_csd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G4t_csd_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("G4t_csd_BJPSIP", "G4t_cdd_BJPSIP");
    }
    else if (channel == "Bdjpsieta1")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIP_abs",
            "E2t_ccdd_BJPSIP_arg",
            "dP4EW_ucd_BPJPSI_abs",
            "dP4EW_ucd_BPJPSI_arg",
            "EA2t_ccdd_BJPSIP_abs",
            "EA2t_ccdd_BJPSIP_arg",
            "EA2t_ccsd_BJPSIP_abs",
            "EA2t_ccsd_BJPSIP_arg",
            "EA2_ddcd_BPJPSI_abs",
            "EA2_ddcd_BPJPSI_arg",
            "G2t_dcd_BJPSIP_abs",
            "G2t_dcd_BJPSIP_arg",
            "G4t_cdd_BJPSIP_abs",
            "G4t_cdd_BJPSIP_arg",
            "G4t_csd_BJPSIP_abs",
            "G4t_csd_BJPSIP_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccdd_BJPSIP_abs", 0., 7.0711);
        addAmplitudeParameter("E2t_ccdd_BJPSIP_arg", 0., 0.);
        addAmplitudeParameter("dP4EW_ucd_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        registerEWP("dP4EW_ucd_BPJPSI");
        addAmplitudeParameter("dP4EW_ucd_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccdd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("EA2t_ccdd_BJPSIP_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2t_ccsd_BJPSIP_abs", 0., 4.0);
        addAmplitudeParameter("EA2t_ccsd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcd_BPJPSI_abs", 0., 4.0);
        addAmplitudeParameter("EA2_ddcd_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G2t_dcd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_cdd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G4t_cdd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_csd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G4t_csd_BJPSIP_arg", -M_PI, M_PI);
    }
    else if (channel == "Bpjpsikp")
    {
        vector<string> params = {
            "E2t_ccsd_BJPSIP_abs",
            "E2t_ccsd_BJPSIP_arg",
            "G2t_scd_BJPSIP_abs",
            "G2t_scd_BJPSIP_arg",
            "dP2EW_scu_BPJPSI_abs",
            "dP2EW_scu_BPJPSI_arg",
            "EA1_sdcd_BPJPSI_abs",
            "EA1_sdcd_BPJPSI_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("E2t_ccsd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccsd_BJPSIP_arg", 0., 0.);
        addAmplitudeParameter("G2t_scd_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G2t_scd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("dP2EW_scu_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        registerEWP("dP2EW_scu_BPJPSI");
        addAmplitudeParameter("dP2EW_scu_BPJPSI_arg", -M_PI, M_PI);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("EA1_sdcd_BPJPSI_abs", 0., 4.);
            addAmplitudeParameter("EA1_sdcd_BPJPSI_arg", -M_PI, M_PI);
        }
        else if (flagPositiveEA1P)
        {
            if (flagSmallEA1P)
            {
                addAmplitudeParameter("EA1_sdcd_BPJPSI_abs", 0., 1.5);
            }
            else
            {
                addAmplitudeParameter("EA1_sdcd_BPJPSI_abs", 1.5, 4.);
            }
            addAmplitudeParameter("EA1_sdcd_BPJPSI_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("EA1_sdcd_BPJPSI_abs", 0., 4.);
            addAmplitudeParameter("EA1_sdcd_BPJPSI_arg", M_PI/2., 3*M_PI/2.);
        }
    }
    else if (channel == "Bpjpsipp")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIP_abs",
            "E2t_ccdd_BJPSIP_arg",
            "G2t_dcd_BJPSIP_abs",
            "G2t_dcd_BJPSIP_arg",
            "dP2EW_dcu_BPJPSI_abs",
            "dP2EW_dcu_BPJPSI_arg",
            "EA1_ddcd_BPJPSI_abs",
            "EA1_ddcd_BPJPSI_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("E2t_ccdd_BJPSIP_abs", 0., 4.0);
        addAmplitudeParameter("E2t_ccdd_BJPSIP_arg", 0., 0.);
        addAmplitudeParameter("G2t_dcd_BJPSIP_abs", 0., 4.0);
        addAmplitudeParameter("G2t_dcd_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("dP2EW_dcu_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_dcu_BPJPSI_arg", -M_PI, M_PI);
        registerEWP("dP2EW_dcu_BPJPSI");
        addSU3Pair("dP2EW_dcu_BPJPSI", "dP2EW_scu_BPJPSI");
        addAmplitudeParameter("EA1_ddcd_BPJPSI_abs", 0., 4.);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("EA1_ddcd_BPJPSI_abs", 0., 4.);
            addAmplitudeParameter("EA1_ddcd_BPJPSI_arg", -M_PI, M_PI);
        }
        else if (flagPositiveEA1P)
        {
            if(flagSmallEA1P)
            {
                addAmplitudeParameter("EA1_ddcd_BPJPSI_abs", 0., 1.5);
            }
            else
            {
                addAmplitudeParameter("EA1_ddcd_BPJPSI_abs", 1.5, 4.);
            }
            addAmplitudeParameter("EA1_ddcd_BPJPSI_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("EA1_ddcd_BPJPSI_abs", 0., 4.);
            addAmplitudeParameter("EA1_ddcd_BPJPSI_arg", M_PI/2., 3*M_PI/2.);
        }
        addSU3Pair("EA1_ddcd_BPJPSI", "EA1_sdcd_BPJPSI");
    }
    else if (channel == "Bsjpsip0")
    {
        vector<string> params = {
            "dP4EW_ucs_BPJPSI_abs",
            "dP4EW_ucs_BPJPSI_arg",
            "EA2_ddcs_BPJPSI_abs",
            "EA2_ddcs_BPJPSI_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("dP4EW_ucs_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BPJPSI_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BPJPSI");
        addSU3Pair("dP4EW_ucs_BPJPSI", "dP4EW_ucd_BPJPSI");
        addAmplitudeParameter("EA2_ddcs_BPJPSI_abs", 0., 4.);
        addAmplitudeParameter("EA2_ddcs_BPJPSI_arg", 0., 0.);
        addSU3Pair("EA2_ddcs_BPJPSI", "EA2_ddcd_BPJPSI");
    }
    else if (channel == "Bsjpsik0b")
    {
        vector<string> params = {
           "E2t_ccds_BJPSIP_abs",
            "E2t_ccds_BJPSIP_arg",
            "G2t_dcs_BJPSIP_abs",
            "G2t_dcs_BJPSIP_arg"};
        channelParameters[channel] = params;
       addAmplitudeParameter("E2t_ccds_BJPSIP_abs", 0., 4.0);
        addAmplitudeParameter("E2t_ccds_BJPSIP_arg", 0., 0.);
        addSU3Pair("E2t_ccds_BJPSIP", "E2t_ccdd_BJPSIP");
        addAmplitudeParameter("G2t_dcs_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G2t_dcs_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("G2t_dcs_BJPSIP", "G2t_dcd_BJPSIP");
    }
    else if (channel == "Bsjpsieta8")
    {
        vector<string> params = {
            "E2t_ccss_BJPSIP_abs",
            "E2t_ccss_BJPSIP_arg",
            "EA2_ddcs_BPJPSI_abs",
            "EA2_ddcs_BPJPSI_arg",
            "G2t_scs_BJPSIP_abs",
            "G2t_scs_BJPSIP_arg",
            "G4t_cds_BJPSIP_abs",
            "G4t_cds_BJPSIP_arg",
            "G4t_css_BJPSIP_abs",
            "G4t_css_BJPSIP_arg",
            "EA2t_ccds_BJPSIP_abs",
            "EA2t_ccds_BJPSIP_arg",
            "EA2t_ccss_BJPSIP_abs",
            "EA2t_ccss_BJPSIP_arg",
            "dP4EW_ucs_BPJPSI_abs",
            "dP4EW_ucs_BPJPSI_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("E2t_ccss_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccss_BJPSIP_arg", 0., 0.);
        addSU3Pair("E2t_ccss_BJPSIP", "E2t_ccsd_BJPSIP");
        addAmplitudeParameter("dP4EW_ucs_BPJPSI_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BPJPSI_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BPJPSI");
        addSU3Pair("dP4EW_ucs_BPJPSI", "dP4EW_ucd_BPJPSI");
        addAmplitudeParameter("EA2_ddcs_BPJPSI_abs", 0., 7.0711);
        addAmplitudeParameter("EA2_ddcs_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scs_BJPSIP_abs", 0., 4.);
        // if(flagPositiveG2tP)
        // {
        //     addAmplitudeParameter("G2t_scs_BJPSIP_arg", -M_PI/2., M_PI/2.);
        // }
        // else
        // {
        //     addAmplitudeParameter("G2t_scs_BJPSIP_arg", M_PI/2., 3.*M_PI/2.);
        // }
        addAmplitudeParameter("G2t_scs_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("G2t_scs_BJPSIP", "G2t_scd_BJPSIP");
        addAmplitudeParameter("G4t_cds_BJPSIP_abs", 0., 22.3607);
        addAmplitudeParameter("G4t_cds_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("G4t_cds_BJPSIP", "G4t_cdd_BJPSIP");
        addAmplitudeParameter("G4t_css_BJPSIP_abs", 0., 31.6228);
        addAmplitudeParameter("G4t_css_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("G4t_css_BJPSIP", "G4t_cds_BJPSIP");
        addAmplitudeParameter("EA2t_ccds_BJPSIP_abs", 0., 7.0711);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("EA2t_ccds_BJPSIP_arg", -M_PI, M_PI);
        }
        else if (flagPositiveImEA2tP)
        {
            addAmplitudeParameter("EA2t_ccds_BJPSIP_arg", 0., M_PI);
        }
        else
        {
            addAmplitudeParameter("EA2t_ccds_BJPSIP_arg", -M_PI, 0.);
        }
        addSU3Pair("EA2t_ccds_BJPSIP", "EA2t_ccdd_BJPSIP");
        addAmplitudeParameter("EA2t_ccss_BJPSIP_abs", 0., 7.0711);
        addAmplitudeParameter("EA2t_ccss_BJPSIP_arg", -M_PI, M_PI);
        addSU3Pair("EA2t_ccss_BJPSIP", "EA2t_ccds_BJPSIP");
    }
    else if (channel == "Bsjpsieta1")
    {
        vector<string> params = {
            "E2t_ccss_BJPSIP_abs",
            "E2t_ccss_BJPSIP_arg",
            "EA2_ddcs_BPJPSI_abs",
            "EA2_ddcs_BPJPSI_arg",
            "G2t_scs_BJPSIP_abs",
            "G2t_scs_BJPSIP_arg",
            "G4t_cds_BJPSIP_abs",
            "G4t_cds_BJPSIP_arg",
            "G4t_css_BJPSIP_abs",
            "G4t_css_BJPSIP_arg",
            "EA2t_ccds_BJPSIP_abs",
            "EA2t_ccds_BJPSIP_arg",
            "EA2t_ccss_BJPSIP_abs",
            "EA2t_ccss_BJPSIP_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("E2t_ccss_BJPSIP_abs", 0., 7.0711);
        addAmplitudeParameter("E2t_ccss_BJPSIP_arg", 0., 0.);
        // [skip orphan: P4EW_ucs_BPJPSI]
        addAmplitudeParameter("EA2_ddcs_BPJPSI_abs", 0., 7.0711);
        addAmplitudeParameter("EA2_ddcs_BPJPSI_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scs_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G2t_scs_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_cds_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G4t_cds_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_css_BJPSIP_abs", 0., 4.);
        addAmplitudeParameter("G4t_css_BJPSIP_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccds_BJPSIP_abs", 0., 7.0711);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("EA2t_ccds_BJPSIP_arg", -M_PI, M_PI);
        }
        else if (flagPositiveImEA2tP)
        {
            addAmplitudeParameter("EA2t_ccds_BJPSIP_arg", 0., M_PI);
        }
        else
        {
            addAmplitudeParameter("EA2t_ccds_BJPSIP_arg", -M_PI, 0.);
        }
        addAmplitudeParameter("EA2t_ccss_BJPSIP_abs", 0., 7.0711);
        addAmplitudeParameter("EA2t_ccss_BJPSIP_arg", -M_PI, M_PI);
    }
    // Vector channels with helicity amplitudes
    else if (channel == "Bsjpsiphi")
    {
        vector<string> params = {
            "E2t_ccss_BJPSIV_0_abs",
            "E2t_ccss_BJPSIV_0_arg",
            "G2t_scs_BJPSIV_0_abs",
            "G2t_scs_BJPSIV_0_arg",
            "EA2t_ccss_BJPSIV_0_abs",
            "EA2t_ccss_BJPSIV_0_arg",
            "G4t_css_BJPSIV_0_abs",
            "G4t_css_BJPSIV_0_arg",
            "E2t_ccss_BJPSIV_paral_abs",
            "E2t_ccss_BJPSIV_paral_arg",
            "G2t_scs_BJPSIV_paral_abs",
            "G2t_scs_BJPSIV_paral_arg",
            "EA2t_ccss_BJPSIV_paral_abs",
            "EA2t_ccss_BJPSIV_paral_arg",
            "G4t_css_BJPSIV_paral_abs",
            "G4t_css_BJPSIV_paral_arg",
            "E2t_ccss_BJPSIV_perp_abs",
            "E2t_ccss_BJPSIV_perp_arg",
            "G2t_scs_BJPSIV_perp_abs",
            "G2t_scs_BJPSIV_perp_arg",
            "EA2t_ccss_BJPSIV_perp_abs",
            "EA2t_ccss_BJPSIV_perp_arg",
            "G4t_css_BJPSIV_perp_abs",
            "G4t_css_BJPSIV_perp_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccss_BJPSIV_0_abs", 0., 10.198);
        addAmplitudeParameter("E2t_ccss_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccss_BJPSIV_paral_abs", 0., 2.8284);
        addAmplitudeParameter("E2t_ccss_BJPSIV_paral_arg", 0., 2.*M_PI);
        addAmplitudeParameter("E2t_ccss_BJPSIV_perp_abs", 0., 10.198);
        addAmplitudeParameter("E2t_ccss_BJPSIV_perp_arg", 0., 2.*M_PI);
        addAmplitudeParameter("G2t_scs_BJPSIV_0_abs", 0., 28.2843);
        addAmplitudeParameter("G2t_scs_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scs_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scs_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scs_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scs_BJPSIV_perp_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccss_BJPSIV_0_abs", 0., 1.4142);
        addAmplitudeParameter("EA2t_ccss_BJPSIV_0_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2t_ccss_BJPSIV_paral_abs", 0., 1.4142);
        addAmplitudeParameter("EA2t_ccss_BJPSIV_paral_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2t_ccss_BJPSIV_perp_abs", 0., 0.25);
        addAmplitudeParameter("EA2t_ccss_BJPSIV_perp_arg", 0., 2.*M_PI);
        addAmplitudeParameter("G4t_css_BJPSIV_0_abs", 0., 2.);
        addAmplitudeParameter("G4t_css_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_css_BJPSIV_paral_abs", 0., 2.);
        addAmplitudeParameter("G4t_css_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_css_BJPSIV_perp_abs", 0., 2.);
        addAmplitudeParameter("G4t_css_BJPSIV_perp_arg", -M_PI, M_PI);
    }
    else if (channel == "Bsjpsiom")
    {
        vector<string> params = {
            "EA2t_ccds_BJPSIV_0_abs",
            "EA2t_ccds_BJPSIV_0_arg",
            "G4t_cds_BJPSIV_0_abs",
            "G4t_cds_BJPSIV_0_arg",
            "dP4EW_ucs_BVJPSI_0_abs",
            "dP4EW_ucs_BVJPSI_0_arg",
            "EA2_ddcs_BVJPSI_0_abs",
            "EA2_ddcs_BVJPSI_0_arg",
            "EA2t_ccds_BJPSIV_paral_abs",
            "EA2t_ccds_BJPSIV_paral_arg",
            "G4t_cds_BJPSIV_paral_abs",
            "G4t_cds_BJPSIV_paral_arg",
            "dP4EW_ucs_BVJPSI_paral_abs",
            "dP4EW_ucs_BVJPSI_paral_arg",
            "EA2_ddcs_BVJPSI_paral_abs",
            "EA2_ddcs_BVJPSI_paral_arg",
            "EA2t_ccds_BJPSIV_perp_abs",
            "EA2t_ccds_BJPSIV_perp_arg",
            "G4t_cds_BJPSIV_perp_abs",
            "G4t_cds_BJPSIV_perp_arg",
            "dP4EW_ucs_BVJPSI_perp_abs",
            "dP4EW_ucs_BVJPSI_perp_arg",
            "EA2_ddcs_BVJPSI_perp_abs",
            "EA2_ddcs_BVJPSI_perp_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("EA2t_ccds_BJPSIV_0_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccds_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("EA2t_ccds_BJPSIV_paral_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccds_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccds_BJPSIV_perp_abs", 0., 2.);
        addAmplitudeParameter("EA2t_ccds_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("EA2t_ccds_BJPSIV", "EA2t_ccss_BJPSIV", true);
        addAmplitudeParameter("G4t_cds_BJPSIV_0_abs", 0., 5.);
        addAmplitudeParameter("G4t_cds_BJPSIV_0_arg", 0., 2.*M_PI);
        addAmplitudeParameter("G4t_cds_BJPSIV_paral_abs", 0., 5.);
        addAmplitudeParameter("G4t_cds_BJPSIV_paral_arg", 0., 2.*M_PI);
        addAmplitudeParameter("G4t_cds_BJPSIV_perp_abs", 0., 4.);
        addAmplitudeParameter("G4t_cds_BJPSIV_perp_arg", 0., 2.*M_PI);
        addSU3Pair("G4t_cds_BJPSIV", "G4t_css_BJPSIV", true);
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_0_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_0_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BVJPSI_0");
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_paral_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_paral_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BVJPSI_paral");
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_perp_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_perp_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BVJPSI_perp");
        addAmplitudeParameter("EA2_ddcs_BVJPSI_0_abs", 0., 15.);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_0_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_paral_abs", 0., 15.);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_paral_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_perp_abs", 0., 15.);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_perp_arg", 0., 2.*M_PI);
    }
    else if (channel == "Bsjpsikbst0")
    {
        vector<string> params = {
            "E2t_ccds_BJPSIV_0_abs",
            "E2t_ccds_BJPSIV_0_arg",
            "G2t_dcs_BJPSIV_0_abs",
            "G2t_dcs_BJPSIV_0_arg",
            "E2t_ccds_BJPSIV_paral_abs",
            "E2t_ccds_BJPSIV_paral_arg",
            "G2t_dcs_BJPSIV_paral_abs",
            "G2t_dcs_BJPSIV_paral_arg",
            "E2t_ccds_BJPSIV_perp_abs",
            "E2t_ccds_BJPSIV_perp_arg",
            "G2t_dcs_BJPSIV_perp_abs",
            "G2t_dcs_BJPSIV_perp_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccds_BJPSIV_0_abs", 0., 5.);
        addAmplitudeParameter("E2t_ccds_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccds_BJPSIV_paral_abs", 0., 5.);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("E2t_ccds_BJPSIV_paral_arg", -M_PI, M_PI);
        }
        else if (flagPositiveE2tV)
        {
            addAmplitudeParameter("E2t_ccds_BJPSIV_paral_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("E2t_ccds_BJPSIV_paral_arg", M_PI/2., 3.*M_PI/2.);
        }
        addAmplitudeParameter("E2t_ccds_BJPSIV_perp_abs", 0., 5.);
        addAmplitudeParameter("E2t_ccds_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("E2t_ccds_BJPSIV", "E2t_ccss_BJPSIV", true);
        addAmplitudeParameter("G2t_dcs_BJPSIV_0_abs", 0., 14.1421);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_0_arg", -M_PI, M_PI);
        }
        else if (flagPositiveG2tV)
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_0_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_0_arg", M_PI/2., 3.*M_PI/2.);
        }
        addAmplitudeParameter("G2t_dcs_BJPSIV_paral_abs", 0., 14.1421);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_paral_arg", -M_PI, M_PI);
        }
        else if (flagPositiveG2tV)
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_paral_arg", M_PI/2., 3.*M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_paral_arg", -M_PI/2., M_PI/2.);
        }
        addAmplitudeParameter("G2t_dcs_BJPSIV_perp_abs", 0., 14.1421);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_perp_arg", -M_PI, M_PI);
        }
        else if (flagPositiveG2tV)
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_perp_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("G2t_dcs_BJPSIV_perp_arg", M_PI/2., 3.*M_PI/2.);
        }
        addSU3Pair("G2t_dcs_BJPSIV", "G2t_scs_BJPSIV", true);
    }
    else if (channel == "Bsjpsirho0")
    {
        vector<string> params = {
            "dP4EW_ucs_BVJPSI_0_abs",
            "dP4EW_ucs_BVJPSI_0_arg",
            "EA2_ddcs_BVJPSI_0_abs",
            "EA2_ddcs_BVJPSI_0_arg",
            "dP4EW_ucs_BVJPSI_paral_abs",
            "dP4EW_ucs_BVJPSI_paral_arg",
            "EA2_ddcs_BVJPSI_paral_abs",
            "EA2_ddcs_BVJPSI_paral_arg",
            "dP4EW_ucs_BVJPSI_perp_abs",
            "dP4EW_ucs_BVJPSI_perp_arg",
            "EA2_ddcs_BVJPSI_perp_abs",
            "EA2_ddcs_BVJPSI_perp_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("dP4EW_ucs_BVJPSI_0_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_0_arg", 0., 0.);
        registerEWP("dP4EW_ucs_BVJPSI_0");
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_paral_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_paral_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BVJPSI_paral");
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_perp_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucs_BVJPSI_perp_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucs_BVJPSI_perp");
        addAmplitudeParameter("EA2_ddcs_BVJPSI_0_abs", 0., 14.1421);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_paral_abs", 0., 14.1421);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_perp_abs", 0., 14.1421);
        addAmplitudeParameter("EA2_ddcs_BVJPSI_perp_arg", -M_PI, M_PI);
    }
    else if (channel == "Bdjpsiom")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIV_0_abs",
            "E2t_ccdd_BJPSIV_0_arg",
            "G2t_dcd_BJPSIV_0_abs",
            "G2t_dcd_BJPSIV_0_arg",
            "dP4EW_ucd_BVJPSI_0_abs",
            "dP4EW_ucd_BVJPSI_0_arg",
            "EA2t_ccdd_BJPSIV_0_abs",
            "EA2t_ccdd_BJPSIV_0_arg",
            "EA2_ddcd_BVJPSI_0_abs",
            "EA2_ddcd_BVJPSI_0_arg",
            "G4t_cdd_BJPSIV_0_abs",
            "G4t_cdd_BJPSIV_0_arg",
            "E2t_ccdd_BJPSIV_paral_abs",
            "E2t_ccdd_BJPSIV_paral_arg",
            "G2t_dcd_BJPSIV_paral_abs",
            "G2t_dcd_BJPSIV_paral_arg",
            "dP4EW_ucd_BVJPSI_paral_abs",
            "dP4EW_ucd_BVJPSI_paral_arg",
           "EA2t_ccdd_BJPSIV_paral_abs",
            "EA2t_ccdd_BJPSIV_paral_arg",
            "EA2_ddcd_BVJPSI_paral_abs",
            "EA2_ddcd_BVJPSI_paral_arg",
            "G4t_cdd_BJPSIV_paral_abs",
            "G4t_cdd_BJPSIV_paral_arg",
            "E2t_ccdd_BJPSIV_perp_abs",
            "E2t_ccdd_BJPSIV_perp_arg",
            "G2t_dcd_BJPSIV_perp_abs",
            "G2t_dcd_BJPSIV_perp_arg",
            "dP4EW_ucd_BVJPSI_perp_abs",
            "dP4EW_ucd_BVJPSI_perp_arg",
            "EA2t_ccdd_BJPSIV_perp_abs",
            "EA2t_ccdd_BJPSIV_perp_arg",
            "EA2_ddcd_BVJPSI_perp_abs",
            "EA2_ddcd_BVJPSI_perp_arg",
            "G4t_cdd_BJPSIV_perp_abs",
            "G4t_cdd_BJPSIV_perp_arg"};

        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccdd_BJPSIV_0_abs", 0., 5.);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_paral_abs", 0., 5.);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_perp_abs", 0., 5.);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("E2t_ccdd_BJPSIV", "E2t_ccds_BJPSIV", true);
        addAmplitudeParameter("G2t_dcd_BJPSIV_0_abs", 0., 8.);
        addAmplitudeParameter("G2t_dcd_BJPSIV_0_arg", 0., 2.*M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_paral_abs", 0., 8.);
        addAmplitudeParameter("G2t_dcd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_perp_abs", 0., 8.);
        addAmplitudeParameter("G2t_dcd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("G2t_dcd_BJPSIV", "G2t_dcs_BJPSIV", true);
        addAmplitudeParameter("dP4EW_ucd_BVJPSI_0_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucd_BVJPSI_0_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucd_BVJPSI_0");
        addAmplitudeParameter("dP4EW_ucd_BVJPSI_paral_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucd_BVJPSI_paral_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucd_BVJPSI_paral");
        addAmplitudeParameter("dP4EW_ucd_BVJPSI_perp_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP4EW_ucd_BVJPSI_perp_arg", -M_PI, M_PI);
        registerEWP("dP4EW_ucd_BVJPSI_perp");
        addSU3Pair("dP4EW_ucd_BVJPSI", "dP4EW_ucs_BVJPSI", true);
        addAmplitudeParameter("EA2t_ccdd_BJPSIV_0_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccdd_BJPSIV_0_arg", 0., 2.*M_PI);
        addAmplitudeParameter("EA2t_ccdd_BJPSIV_paral_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccdd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccdd_BJPSIV_perp_abs", 0., 2.);
        addAmplitudeParameter("EA2t_ccdd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("EA2t_ccdd_BJPSIV", "EA2t_ccds_BJPSIV", true);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_0_abs", 0., 14.1421);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_paral_abs", 0., 14.1421);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_perp_abs", 0., 14.1421);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_perp_arg", -M_PI, M_PI);
        addSU3Pair("EA2_ddcd_BVJPSI", "EA2_ddcs_BVJPSI", true);
        addAmplitudeParameter("G4t_cdd_BJPSIV_0_abs", 0., 4.);
        addAmplitudeParameter("G4t_cdd_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_cdd_BJPSIV_paral_abs", 0., 4.);
        addAmplitudeParameter("G4t_cdd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_cdd_BJPSIV_perp_abs", 0., 4.);
        addAmplitudeParameter("G4t_cdd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("G4t_cdd_BJPSIV", "G4t_cds_BJPSIV", true);
    }
    else if (channel == "Bdjpsikst0")
    {
        vector<string> params = {
            "E2t_ccsd_BJPSIV_0_abs",
            "E2t_ccsd_BJPSIV_0_arg",
            "G2t_scd_BJPSIV_0_abs",
            "G2t_scd_BJPSIV_0_arg",
            "E2t_ccsd_BJPSIV_paral_abs",
            "E2t_ccsd_BJPSIV_paral_arg",
            "G2t_scd_BJPSIV_paral_abs",
            "G2t_scd_BJPSIV_paral_arg",
            "E2t_ccsd_BJPSIV_perp_abs",
            "E2t_ccsd_BJPSIV_perp_arg",
            "G2t_scd_BJPSIV_perp_abs",
            "G2t_scd_BJPSIV_perp_arg"};
        channelParameters[channel] = params;
        addAmplitudeParameter("E2t_ccsd_BJPSIV_0_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_paral_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_paral_arg", 0., 2.*M_PI);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_perp_abs", 0., 4.);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_perp_arg", 0., 2.*M_PI);
        addSU3Pair("E2t_ccsd_BJPSIV", "E2t_ccss_BJPSIV", true);
        addAmplitudeParameter("G2t_scd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scd_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("G2t_scd_BJPSIV", "G2t_scs_BJPSIV", true);
    }
    else if (channel == "Bdjpsirho0")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIV_0_abs",
            "E2t_ccdd_BJPSIV_0_arg",
            "EA2_ddcd_BVJPSI_0_abs",
            "EA2_ddcd_BVJPSI_0_arg",
            "G2t_dcd_BJPSIV_0_abs",
            "G2t_dcd_BJPSIV_0_arg",
            "E2t_ccdd_BJPSIV_paral_abs",
            "E2t_ccdd_BJPSIV_paral_arg",
            "EA2_ddcd_BVJPSI_paral_abs",
            "EA2_ddcd_BVJPSI_paral_arg",
            "G2t_dcd_BJPSIV_paral_abs",
            "G2t_dcd_BJPSIV_paral_arg",
            "E2t_ccdd_BJPSIV_perp_abs",
            "E2t_ccdd_BJPSIV_perp_arg",
            "EA2_ddcd_BVJPSI_perp_abs",
            "EA2_ddcd_BVJPSI_perp_arg",
            "G2t_dcd_BJPSIV_perp_abs",
            "G2t_dcd_BJPSIV_perp_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccdd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("E2t_ccdd_BJPSIV", "E2t_ccsd_BJPSIV", true);
        // [skip orphan: P4EW_ucd_BVJPSI]
        addAmplitudeParameter("EA2_ddcd_BVJPSI_0_abs", 0., 8.);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_paral_abs", 0., 8.);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_perp_abs", 0., 8.);
        addAmplitudeParameter("EA2_ddcd_BVJPSI_perp_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_dcd_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_dcd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_dcd_BJPSIV_perp_arg", -M_PI, M_PI);
    }
    else if (channel == "Bdjpsiphi")
    {
        vector<string> params = {
            "EA2t_ccsd_BJPSIV_0_abs",
            "EA2t_ccsd_BJPSIV_0_arg",
            "G4t_csd_BJPSIV_0_abs",
            "G4t_csd_BJPSIV_0_arg",
            "EA2t_ccsd_BJPSIV_paral_abs",
            "EA2t_ccsd_BJPSIV_paral_arg",
            "G4t_csd_BJPSIV_paral_abs",
            "G4t_csd_BJPSIV_paral_arg",
            "EA2t_ccsd_BJPSIV_perp_abs",
            "EA2t_ccsd_BJPSIV_perp_arg",
            "G4t_csd_BJPSIV_perp_abs",
            "G4t_csd_BJPSIV_perp_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("EA2t_ccsd_BJPSIV_0_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccsd_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("EA2t_ccsd_BJPSIV_paral_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccsd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA2t_ccsd_BJPSIV_perp_abs", 0., 1.);
        addAmplitudeParameter("EA2t_ccsd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("EA2t_ccsd_BJPSIV", "EA2t_ccss_BJPSIV", true);
        addAmplitudeParameter("G4t_csd_BJPSIV_0_abs", 0., 1.);
        addAmplitudeParameter("G4t_csd_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_csd_BJPSIV_paral_abs", 0., 1.);
        addAmplitudeParameter("G4t_csd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G4t_csd_BJPSIV_perp_abs", 0., 1.);
        addAmplitudeParameter("G4t_csd_BJPSIV_perp_arg", -M_PI, M_PI);
        addSU3Pair("G4t_csd_BJPSIV", "G4t_css_BJPSIV", true);
    }
    else if (channel == "Bpjpsikstp")
    {
        vector<string> params = {
            "E2t_ccsd_BJPSIV_0_abs",
            "E2t_ccsd_BJPSIV_0_arg",
            "dP2EW_scu_BJPSIV_0_abs",
            "dP2EW_scu_BJPSIV_0_arg",
            "EA1_sdcd_BVJPSI_0_abs",
            "EA1_sdcd_BVJPSI_0_arg",
            "G2t_scd_BJPSIV_0_abs",
            "G2t_scd_BJPSIV_0_arg",
            "E2t_ccsd_BJPSIV_paral_abs",
            "E2t_ccsd_BJPSIV_paral_arg",
            "dP2EW_scu_BJPSIV_paral_abs",
            "dP2EW_scu_BJPSIV_paral_arg",
            "EA1_sdcd_BVJPSI_paral_abs",
            "EA1_sdcd_BVJPSI_paral_arg",
            "G2t_scd_BJPSIV_paral_abs",
            "G2t_scd_BJPSIV_paral_arg",
            "E2t_ccsd_BJPSIV_perp_abs",
            "E2t_ccsd_BJPSIV_perp_arg",
            "dP2EW_scu_BJPSIV_perp_abs",
            "dP2EW_scu_BJPSIV_perp_arg",
            "EA1_sdcd_BVJPSI_perp_abs",
            "EA1_sdcd_BVJPSI_perp_arg",
            "G2t_scd_BJPSIV_perp_abs",
            "G2t_scd_BJPSIV_perp_arg"};

        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccsd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccsd_BJPSIV_perp_arg", -M_PI, M_PI);
        addAmplitudeParameter("dP2EW_scu_BJPSIV_0_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_scu_BJPSIV_0_arg", -M_PI, M_PI);
        registerEWP("dP2EW_scu_BJPSIV_0");
        addAmplitudeParameter("dP2EW_scu_BJPSIV_paral_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_scu_BJPSIV_paral_arg", -M_PI, M_PI);
        registerEWP("dP2EW_scu_BJPSIV_paral");
        addAmplitudeParameter("dP2EW_scu_BJPSIV_perp_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_scu_BJPSIV_perp_arg", -M_PI, M_PI);
        registerEWP("dP2EW_scu_BJPSIV_perp");
        addAmplitudeParameter("EA1_sdcd_BVJPSI_0_abs", 0., 15.);
        addAmplitudeParameter("EA1_sdcd_BVJPSI_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA1_sdcd_BVJPSI_paral_abs", 0., 15.);
        addAmplitudeParameter("EA1_sdcd_BVJPSI_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA1_sdcd_BVJPSI_perp_abs", 0., 15.);
        addAmplitudeParameter("EA1_sdcd_BVJPSI_perp_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scd_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_scd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_scd_BJPSIV_perp_arg", -M_PI, M_PI);
    }
    else if (channel == "Bpjpsirhop")
    {
        vector<string> params = {
            "E2t_ccdd_BJPSIV_0_abs",
            "E2t_ccdd_BJPSIV_0_arg",
            "dP2EW_dcu_BJPSIV_0_abs",
            "dP2EW_dcu_BJPSIV_0_arg",
            "EA1_ddcd_BVJPSI_0_abs",
            "EA1_ddcd_BVJPSI_0_arg",
            "G2t_dcd_BJPSIV_0_abs",
            "G2t_dcd_BJPSIV_0_arg",
            "E2t_ccdd_BJPSIV_paral_abs",
            "E2t_ccdd_BJPSIV_paral_arg",
            "dP2EW_dcu_BJPSIV_paral_abs",
            "dP2EW_dcu_BJPSIV_paral_arg",
            "EA1_ddcd_BVJPSI_paral_abs",
            "EA1_ddcd_BVJPSI_paral_arg",
            "G2t_dcd_BJPSIV_paral_abs",
            "G2t_dcd_BJPSIV_paral_arg",
            "E2t_ccdd_BJPSIV_perp_abs",
            "E2t_ccdd_BJPSIV_perp_arg",
            "dP2EW_dcu_BJPSIV_perp_abs",
            "dP2EW_dcu_BJPSIV_perp_arg",
            "EA1_ddcd_BVJPSI_perp_abs",
            "EA1_ddcd_BVJPSI_perp_arg",
            "G2t_dcd_BJPSIV_perp_abs",
            "G2t_dcd_BJPSIV_perp_arg"};

        channelParameters[channel] = params;

        addAmplitudeParameter("E2t_ccdd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_0_arg", 0., 0.);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("E2t_ccdd_BJPSIV_perp_arg", -M_PI, M_PI);
        addAmplitudeParameter("dP2EW_dcu_BJPSIV_0_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_dcu_BJPSIV_0_arg", -M_PI, M_PI);
        registerEWP("dP2EW_dcu_BJPSIV_0");
        addAmplitudeParameter("dP2EW_dcu_BJPSIV_paral_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_dcu_BJPSIV_paral_arg", -M_PI, M_PI);
        registerEWP("dP2EW_dcu_BJPSIV_paral");
        addAmplitudeParameter("dP2EW_dcu_BJPSIV_perp_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP2EW_dcu_BJPSIV_perp_arg", -M_PI, M_PI);
        registerEWP("dP2EW_dcu_BJPSIV_perp");
        addSU3Pair("dP2EW_dcu_BJPSIV", "dP2EW_scu_BJPSIV", true);
        addAmplitudeParameter("EA1_ddcd_BVJPSI_0_abs", 0., 15.);
        addAmplitudeParameter("EA1_ddcd_BVJPSI_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA1_ddcd_BVJPSI_paral_abs", 0., 15.);
        addAmplitudeParameter("EA1_ddcd_BVJPSI_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("EA1_ddcd_BVJPSI_perp_abs", 0., 15.);
        addAmplitudeParameter("EA1_ddcd_BVJPSI_perp_arg", -M_PI, M_PI);
        addSU3Pair("EA1_ddcd_BVJPSI", "EA1_sdcd_BVJPSI", true);
        addAmplitudeParameter("G2t_dcd_BJPSIV_0_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_dcd_BJPSIV_0_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_paral_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_dcd_BJPSIV_paral_arg", -M_PI, M_PI);
        addAmplitudeParameter("G2t_dcd_BJPSIV_perp_abs", 0., 14.1421);
        addAmplitudeParameter("G2t_dcd_BJPSIV_perp_arg", -M_PI, M_PI);
    }
    else if (channel == "Bsdspdsm")
    {
        // Bs -> Ds+ Ds- parameters (base channel for s->c)
        // b → c(c̄s), spectator s
        vector<string> params = {
            "E1t_sccs_BDDb_abs", "E1t_sccs_BDDb_arg",
            "A2t_cscs_BDbD_abs", "A2t_cscs_BDbD_arg",
            "G1t_scs_BDDb_abs", "G1t_scs_BDDb_arg",
            "G3t_css_BDDb_abs", "G3t_css_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E1t_sccs_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("E1t_sccs_BDDb_arg", 0., 0.);
        addAmplitudeParameter("A2t_cscs_BDbD_abs", 0., 28.2843);
        addAmplitudeParameter("A2t_cscs_BDbD_arg", 0., 2.*M_PI);
        addAmplitudeParameter("G1t_scs_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G1t_scs_BDDb_arg", -M_PI, M_PI);
        addAmplitudeParameter("G3t_css_BDDb_abs", 0., 35.);
        addAmplitudeParameter("G3t_css_BDDb_arg", -M_PI, M_PI);
    }
    else if (channel == "Bsdpdsm")
    {
        // b → c(c̄d), spectator s
        vector<string> params = {
            "E1t_dccs_BDDb_abs", "E1t_dccs_BDDb_arg",
            "G1t_dcs_BDDb_abs", "G1t_dcs_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E1t_dccs_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("E1t_dccs_BDDb_arg", 0., 0.);
        addSU3Pair("E1t_dccs_BDDb", "E1t_sccs_BDDb");
        addAmplitudeParameter("G1t_dcs_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G1t_dcs_BDDb_arg", -1., 2.*M_PI-1.);
        addSU3Pair("G1t_dcs_BDDb", "G1t_scs_BDDb");
    }
    else if (channel == "Bsdpdm")
    {
        // b → c(c̄s), spectator s
        vector<string> params = {
            "A2t_cdcs_BDbD_abs", 
            "A2t_cdcs_BDbD_arg",
            "G3t_dcs_BDDb_abs", "G3t_dcs_BDDb_arg"
};
        channelParameters[channel] = params;

        addAmplitudeParameter("A2t_cdcs_BDbD_abs", 0., 28.2843);
        addAmplitudeParameter("A2t_cdcs_BDbD_arg", 0., 0.);
        addAmplitudeParameter("G3t_cds_BDDb_abs", 0., 35.);
        addAmplitudeParameter("G3t_cds_BDDb_arg", -M_PI, M_PI);
        addSU3Pair("A2t_cdcs_BDbD", "A2t_cscs_BDbD");
        addSU3Pair("G3t_cds_BDDb", "G3t_css_BDDb");
    }
    else if (channel == "Bsd0d0b")
    {
        // b → c(c̄s), spectator s
        vector<string> params = {
            "A2t_cdcs_BDbD_abs", "A2t_cdcs_BDbD_arg",
            "dP3EW_ucs_BDbD_abs", "dP3EW_ucs_BDbD_arg",
            "A2_dcds_BDDb_abs", "A2_dcds_BDDb_arg",
            "G3t_cds_BDDb_abs", "G3t_cds_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("dP3EW_ucs_BDbD_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        registerEWP("dP3EW_ucs_BDbD");
        addAmplitudeParameter("dP3EW_ucs_BDbD_arg", -M_PI, M_PI);
        addAmplitudeParameter("A2_dcds_BDDb_abs", 0., 50.);
        addAmplitudeParameter("A2_dcds_BDDb_arg", -M_PI, M_PI);
    }
    else if (channel == "Bddspdsm")
    {
        // b → c(c̄d), spectator d
        vector<string> params = {
            "A2t_cscd_BDbD_abs", "A2t_cscd_BDbD_arg",
            "G3t_csd_BDDb_abs", "G3t_csd_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("A2t_cscd_BDbD_abs", 0., 28.2843);
        addAmplitudeParameter("A2t_cscd_BDbD_arg", 0, 0);
        addSU3Pair("A2t_cscd_BDbD", "A2t_cscs_BDbD");
        addAmplitudeParameter("G3t_csd_BDDb_abs", 0., 35.);
        addAmplitudeParameter("G3t_csd_BDDb_arg", -M_PI, M_PI);
        addSU3Pair("G3t_csd_BDDb", "G3t_css_BDDb");
    }
    else if (channel == "Bddspdm")
    {
        // b → c(c̄s), spectator d
        vector<string> params = {
            "E1t_sccd_BDDb_abs", "E1t_sccd_BDDb_arg",
            "G1t_scd_BDDb_abs", "G1t_scd_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E1t_sccd_BDDb_abs", 0., 20.);
        addAmplitudeParameter("E1t_sccd_BDDb_arg", 0., 0.);
        addSU3Pair("E1t_sccd_BDDb", "E1t_sccs_BDDb");
        addAmplitudeParameter("G1t_scd_BDDb_abs", 0., 28.2843);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("G1t_scd_BDDb_arg", -M_PI, M_PI);
        }
        else if (flagPositiveG1tD)
        {
            addAmplitudeParameter("G1t_scd_BDDb_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("G1t_scd_BDDb_arg", M_PI/2., 3*M_PI/2.);
        }
        addSU3Pair("G1t_scd_BDDb", "G1t_scs_BDDb");
    }
    else if (channel == "Bddpdm")
    {
        // b → c(c̄d), spectator d
        vector<string> params = {
            "E1t_dccd_BDDb_abs", "E1t_dccd_BDDb_arg",
            "A2t_cdcd_BDbD_abs", "A2t_cdcd_BDbD_arg",
            "G1t_dcd_BDDb_abs", "G1t_dcd_BDDb_arg",
            "G3t_cdd_BDDb_abs", "G3t_cdd_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E1t_dccd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("E1t_dccd_BDDb_arg", 0., 0.);
        addSU3Pair("E1t_dccd_BDDb", "E1t_dccs_BDDb");
        addAmplitudeParameter("A2t_cdcd_BDbD_abs", 0., 28.2843);
        addAmplitudeParameter("A2t_cdcd_BDbD_arg", 0., 2.*M_PI);
        addSU3Pair("A2t_cdcd_BDbD", "A2t_cdcs_BDbD");
        addAmplitudeParameter("G1t_dcd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G1t_dcd_BDDb_arg", 0., 2.*M_PI);
        addSU3Pair("G1t_dcd_BDDb", "G1t_dcs_BDDb");
        addAmplitudeParameter("G3t_cdd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G3t_cdd_BDDb_arg", -M_PI, M_PI);
        addSU3Pair("G3t_cdd_BDDb", "G3t_cds_BDDb");
    }
    else if (channel == "Bdd0d0b")
    {
        // b → c(c̄d), spectator d
        vector<string> params = {
            "A2t_cdcd_BDbD_abs", "A2t_cdcd_BDbD_arg",
            "dP3EW_ucd_BDbD_abs", "dP3EW_ucd_BDbD_arg",
            "A2_dcdd_BDDb_abs", "A2_dcdd_BDDb_arg",
            "G3t_cdd_BDDb_abs", "G3t_cdd_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("A2t_cdcd_BDbD_abs", 0., 28.2843);
        addAmplitudeParameter("A2t_cdcd_BDbD_arg", 0., 0.);
        addAmplitudeParameter("dP3EW_ucd_BDbD_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP3EW_ucd_BDbD_arg", -M_PI, M_PI);
        registerEWP("dP3EW_ucd_BDbD");
        addSU3Pair("dP3EW_ucd_BDbD", "dP3EW_ucs_BDbD");
        addAmplitudeParameter("A2_dcdd_BDDb_abs", 0., 50.);
        addAmplitudeParameter("A2_dcdd_BDDb_arg", -M_PI, M_PI);
        addSU3Pair("A2_dcdd_BDDb", "A2_dcds_BDDb");
        addAmplitudeParameter("G3t_cdd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G3t_cdd_BDDb_arg", -M_PI, M_PI);
    }
    else if (channel == "Bpdpd0b")
    {
        // b → c(c̄d), spectator u
        vector<string> params = {
            "E1t_dccd_BDDb_abs", "E1t_dccd_BDDb_arg",
            "dP1EW_dcu_BDDb_abs", "dP1EW_dcu_BDDb_arg",
            "A1_dcdd_BDDb_abs", "A1_dcdd_BDDb_arg",
            "G1t_dcd_BDDb_abs", "G1t_dcd_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E1t_dccd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("E1t_dccd_BDDb_arg", 0., 0.);
        addAmplitudeParameter("dP1EW_dcu_BDDb_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        registerEWP("dP1EW_dcu_BDDb");
        addAmplitudeParameter("dP1EW_dcu_BDDb_arg", -M_PI, M_PI);
        addAmplitudeParameter("A1_dcdd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("A1_dcdd_BDDb_arg", -M_PI, M_PI);
        addAmplitudeParameter("G1t_dcd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G1t_dcd_BDDb_arg", -M_PI, M_PI);
    }
    else if (channel == "Bpdspd0b")
    {
        // b → c(c̄s), spectator u
        vector<string> params = {
            "E1t_sccd_BDDb_abs", "E1t_sccd_BDDb_arg",
            "dP1EW_scu_BDDb_abs", "dP1EW_scu_BDDb_arg",
            "A1_scdd_BDDb_abs", "A1_scdd_BDDb_arg",
            "G1t_scd_BDDb_abs", "G1t_scd_BDDb_arg"};
        channelParameters[channel] = params;

        addAmplitudeParameter("E1t_sccd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("E1t_sccd_BDDb_arg", 0., 0.);
        addAmplitudeParameter("dP1EW_scu_BDDb_abs", 0., (ewp_limit>0.?10.*ewp_limit*sqrt(2.):0.));
        addAmplitudeParameter("dP1EW_scu_BDDb_arg", -M_PI, M_PI);
        registerEWP("dP1EW_scu_BDDb");
        addSU3Pair("dP1EW_scu_BDDb", "dP1EW_dcu_BDDb");
        addAmplitudeParameter("A1_scdd_BDDb_abs", 0., 28.2843);
        if (flagFullPriorRanges)
        {
            addAmplitudeParameter("A1_scdd_BDDb_arg", -M_PI, M_PI);
        }
        else if (flagPositiveA1D)
        {
            addAmplitudeParameter("A1_scdd_BDDb_arg", -M_PI/2., M_PI/2.);
        }
        else
        {
            addAmplitudeParameter("A1_scdd_BDDb_arg", M_PI/2., 3*M_PI/2.);
        }
        addSU3Pair("A1_scdd_BDDb", "A1_dcdd_BDDb");
        addAmplitudeParameter("G1t_scd_BDDb_abs", 0., 28.2843);
        addAmplitudeParameter("G1t_scd_BDDb_arg", -M_PI, M_PI);
    }
    else
    {
        // Handle the case where the channel is not recognized
        cerr << "Error: Unrecognized channel \"" << channel << "\" in DefineParameters." << endl;
        throw runtime_error("Unrecognized channel: " + channel);
    }
}




map<string, double> goldenmodesB_indSU3::DeclareParameters()
{

    // Ensure channelParameters is populated
    for (const auto &channel : channelNamesSU3)
    {
        // Call DefineParameters once per channel
        if (channelParameters.find(channel) == channelParameters.end())
        {
            goldenmodesB_indSU3::DefineParameters(channel);
        }

        // Add parameters to parameterValues
        auto it = channelParameters.find(channel);
        if (it != channelParameters.end())
        {
            for (const auto &param : it->second)
            {
                parameterValues[param] = 1.; // initialize
                cout << "parameter " << param << " added with value: " << parameterValues[param] << endl;
            }
        }
        else
        {
            cerr << "Channel " << channel << " not found in channelParameters." << endl;
        }
    }

    cout << "Declare Parameters called correctly" << endl;
    return parameterValues;
}



TComplex goldenmodesB_indSU3::getPar(const string &baseName) const
{
    if (ewp_limit <= 0.0 &&
        baseName.rfind("dP", 0) == 0 &&
        baseName.find("EW") != std::string::npos)
    {
        return TComplex(0., 0.);
    }

    auto it_abs = parameterValues.find(baseName + "_abs");
    auto it_arg = parameterValues.find(baseName + "_arg");

    if (it_abs != parameterValues.end() && it_arg != parameterValues.end())
        return TComplex(it_abs->second, it_arg->second, kTRUE); // polar form: re = abs*cos(arg), im = abs*sin(arg)

    throw runtime_error("Error: Parameter " + baseName + " not found in parameterValues.");
}


// Setter function: sets the value for a given parameter in the map
void goldenmodesB_indSU3::SetParameterValue(const string &paramName, double value)
{
    parameterValues[paramName] = value; // Insert or update the value for the given parameter name
}

//---------------------------------------------------------------------

double goldenmodesB_indSU3::getParameterValue(const string &paramName) const
{
    // Find the parameter in the parameterValues map
    auto it = parameterValues.find(paramName);

    // If the parameter is found, return its value
    if (it != parameterValues.end())
    {
        return it->second;
    }
    else
    {
        // If the parameter is not found, throw an error or return a default value
        cerr << "Error: TComplex " << paramName << " not found in parameterValues map." << endl;
        throw runtime_error("Parameter not found: " + paramName);
    }
}

//----------------------------------------------------------

// compute decay amplitude for each channel


void goldenmodesB_indSU3::compute_decay_amplitudes(const string &channel)
{

    TComplex amp, ampc;
    TComplex amp_0, ampc_0;
    TComplex amp_paral, ampc_paral;
    TComplex amp_perp, ampc_perp;

    //Normalize the amplitudes by lam_bd_c for Bd mesons and by lam_bs_c for Bs mesons, so that we can factor out the mixing phase in the time-dependent CP asymmetries 

    if (channel == "Bdjpsik0")
    {
        // Bd→J/ψ K⁰: b→c(c̄s), spectator d
        amp = lam_bs_c * getPar("E2t_ccsd_BJPSIP") - lam_bs_u * getPar("G2t_scd_BJPSIP");
        amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = lamst_bs_c * getPar("E2t_ccsd_BJPSIP") - lamst_bs_u * getPar("G2t_scd_BJPSIP");
        ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E2t_ccsd_BJPSIP"),
                          -getPar("G2t_scd_BJPSIP"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bdjpsip0")
    {
        // Bd→J/ψ π⁰: b→c(c̄d), spectator d
        amp = (lam_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI")) -
               lam_bd_u * (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") + getPar("G2t_dcd_BJPSIP"))) /
              sqrt(2.);
              amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI")) -
                lamst_bd_u * (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") + getPar("G2t_dcd_BJPSIP"))) /
               sqrt(2.);
                ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI")) / sqrt(2.),
                          -(getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") + getPar("G2t_dcd_BJPSIP")) / sqrt(2.));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bdjpsieta8")
    {
        // Bd→J/ψ eta_8: b→c(c̄d), spectator d
        amp = ((lam_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI") + 2. * getPar("EA2t_ccdd_BJPSIP") - 2. * getPar("EA2t_ccsd_BJPSIP"))) +
               lam_bd_u * (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") - getPar("G2t_dcd_BJPSIP") - 2. * getPar("G4t_cdd_BJPSIP") + 2. * getPar("G4t_csd_BJPSIP"))) /
              sqrt(6.);
              amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = ((lamst_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI") + 2. * getPar("EA2t_ccdd_BJPSIP") - 2. * getPar("EA2t_ccsd_BJPSIP"))) +
                lamst_bd_u * (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") - getPar("G2t_dcd_BJPSIP") - 2. * getPar("G4t_cdd_BJPSIP") + 2. * getPar("G4t_csd_BJPSIP"))) /
               sqrt(6.);
                ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI") + 2. * getPar("EA2t_ccdd_BJPSIP") - 2. * getPar("EA2t_ccsd_BJPSIP")) / sqrt(6.),
                          (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") - getPar("G2t_dcd_BJPSIP") - 2. * getPar("G4t_cdd_BJPSIP") + 2. * getPar("G4t_csd_BJPSIP")) / sqrt(6.));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bdjpsieta1")
    {
        // Bd→J/ψ eta_1: b→c(c̄d), spectator d
        amp = ((lam_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI") + 2. * getPar("EA2t_ccdd_BJPSIP") + getPar("EA2t_ccsd_BJPSIP"))) +
               lam_bd_u * (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") - getPar("G2t_dcd_BJPSIP") - 2. * getPar("G4t_cdd_BJPSIP") - getPar("G4t_csd_BJPSIP"))) /
              sqrt(3.);
                amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = ((lamst_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI") + 2. * getPar("EA2t_ccdd_BJPSIP") + getPar("EA2t_ccsd_BJPSIP"))) +
                lamst_bd_u * (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") - getPar("G2t_dcd_BJPSIP") - 2. * getPar("G4t_cdd_BJPSIP") - getPar("G4t_csd_BJPSIP"))) /
               sqrt(3.);
                ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          (getPar("E2t_ccdd_BJPSIP") + getPar("dP4EW_ucd_BPJPSI") + 2. * getPar("EA2t_ccdd_BJPSIP") + getPar("EA2t_ccsd_BJPSIP")) / sqrt(3.),
                          (getPar("EA2_ddcd_BPJPSI") + getPar("dP4EW_ucd_BPJPSI") - getPar("G2t_dcd_BJPSIP") - 2. * getPar("G4t_cdd_BJPSIP") - getPar("G4t_csd_BJPSIP")) / sqrt(3.));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bpjpsikp")
    {
        // B⁺→J/ψ K⁺: b→c(c̄s), spectator u
        amp = lam_bs_c * (getPar("E2t_ccsd_BJPSIP") + getPar("dP2EW_scu_BPJPSI")) +
              lam_bs_u * (getPar("EA1_sdcd_BPJPSI") + getPar("dP2EW_scu_BPJPSI") - getPar("G2t_scd_BJPSIP"));
        ampc = lamst_bs_c * (getPar("E2t_ccsd_BJPSIP") + getPar("dP2EW_scu_BPJPSI")) +
               lamst_bs_u * (getPar("EA1_sdcd_BPJPSI") + getPar("dP2EW_scu_BPJPSI") - getPar("G2t_scd_BJPSIP"));
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E2t_ccsd_BJPSIP") + getPar("dP2EW_scu_BPJPSI"),
                          getPar("EA1_sdcd_BPJPSI") + getPar("dP2EW_scu_BPJPSI") - getPar("G2t_scd_BJPSIP"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bpjpsipp")
    {
        // B⁺→J/ψ π⁺: b→c(c̄d), spectator u
        amp = lam_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP2EW_dcu_BPJPSI")) +
              lam_bd_u * (getPar("EA1_ddcd_BPJPSI") + getPar("dP2EW_dcu_BPJPSI") - getPar("G2t_dcd_BJPSIP"));
        ampc = lamst_bd_c * (getPar("E2t_ccdd_BJPSIP") + getPar("dP2EW_dcu_BPJPSI")) +
               lamst_bd_u * (getPar("EA1_ddcd_BPJPSI") + getPar("dP2EW_dcu_BPJPSI") - getPar("G2t_dcd_BJPSIP"));
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E2t_ccdd_BJPSIP") + getPar("dP2EW_dcu_BPJPSI"),
                          getPar("EA1_ddcd_BPJPSI") + getPar("dP2EW_dcu_BPJPSI") - getPar("G2t_dcd_BJPSIP"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsjpsip0")
    {
        // Bs→J/ψ π⁰: b→c(c̄s), spectator s
        amp = -(lam_bs_c * getPar("dP4EW_ucs_BPJPSI") + lam_bs_u * (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI"))) / sqrt(2.);
        amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = -(lamst_bs_c * getPar("dP4EW_ucs_BPJPSI") + lamst_bs_u * (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI"))) / sqrt(2.);
        ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          -getPar("dP4EW_ucs_BPJPSI") / sqrt(2.),
                          -(getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI")) / sqrt(2.));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsjpsik0b")
    {
        // Bs→J/ψ \bar{K}⁰: b→c(c̄d), spectator s
        amp = lam_bd_c * getPar("E2t_ccds_BJPSIP") - lam_bd_u * getPar("G2t_dcs_BJPSIP");
        amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = lamst_bd_c * getPar("E2t_ccds_BJPSIP") - lamst_bd_u * getPar("G2t_dcs_BJPSIP");
        ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E2t_ccds_BJPSIP"),
                          -getPar("G2t_dcs_BJPSIP"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsjpsieta8")
    {
        // Bs→J/ψ eta_8: b→c(c̄s), spectator s
        amp = ((lam_bs_c * (-2. * getPar("E2t_ccss_BJPSIP") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("EA2t_ccds_BJPSIP") - 2. * getPar("EA2t_ccss_BJPSIP"))) +
               lam_bs_u * (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("G2t_scs_BJPSIP") - 2. * getPar("G4t_cds_BJPSIP") + 2. * getPar("G4t_css_BJPSIP"))) /
              sqrt(6.);
                amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = ((lamst_bs_c * (-2. * getPar("E2t_ccss_BJPSIP") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("EA2t_ccds_BJPSIP") - 2. * getPar("EA2t_ccss_BJPSIP"))) +
                lamst_bs_u * (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("G2t_scs_BJPSIP") - 2. * getPar("G4t_cds_BJPSIP") + 2. * getPar("G4t_css_BJPSIP"))) /
               sqrt(6.);
                ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          (-2. * getPar("E2t_ccss_BJPSIP") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("EA2t_ccds_BJPSIP") - 2. * getPar("EA2t_ccss_BJPSIP")) / sqrt(6.),
                          (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("G2t_scs_BJPSIP") - 2. * getPar("G4t_cds_BJPSIP") + 2. * getPar("G4t_css_BJPSIP")) / sqrt(6.));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsjpsieta1")
    {
        // Bs→J/ψ eta_1: b→c(c̄s), spectator s
        amp = ((lam_bs_c * (getPar("E2t_ccss_BJPSIP") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("EA2t_ccds_BJPSIP") + getPar("EA2t_ccss_BJPSIP"))) +
               lam_bs_u * (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI") - getPar("G2t_scs_BJPSIP") - 2. * getPar("G4t_cds_BJPSIP") - getPar("G4t_css_BJPSIP"))) /
              sqrt(3.);
                amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = ((lamst_bs_c * (getPar("E2t_ccss_BJPSIP") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("EA2t_ccds_BJPSIP") + getPar("EA2t_ccss_BJPSIP"))) +
                lamst_bs_u * (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI") - getPar("G2t_scs_BJPSIP") - 2. * getPar("G4t_cds_BJPSIP") - getPar("G4t_css_BJPSIP"))) /
               sqrt(3.);
                ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          (getPar("E2t_ccss_BJPSIP") + getPar("dP4EW_ucs_BPJPSI") + 2. * getPar("EA2t_ccds_BJPSIP") + getPar("EA2t_ccss_BJPSIP")) / sqrt(3.),
                          (getPar("EA2_ddcs_BPJPSI") + getPar("dP4EW_ucs_BPJPSI") - getPar("G2t_scs_BJPSIP") - 2. * getPar("G4t_cds_BJPSIP") - getPar("G4t_css_BJPSIP")) / sqrt(3.));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsjpsiphi")
    {
        // Bs→J/ψ φ: b→c(c̄s), spectator s
        amp_0 = -lam_bs_c * (getPar("E2t_ccss_BJPSIV_0") + getPar("EA2t_ccss_BJPSIV_0")) +
                lam_bs_u * (getPar("G2t_scs_BJPSIV_0") + getPar("G4t_css_BJPSIV_0"));
                amp_0 /= lam_bs_c; // Normalize by lam_bs_c
        ampc_0 = -lamst_bs_c * (getPar("E2t_ccss_BJPSIV_0") + getPar("EA2t_ccss_BJPSIV_0")) +
                 lamst_bs_u * (getPar("G2t_scs_BJPSIV_0") + getPar("G4t_css_BJPSIV_0"));
                ampc_0 /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_paral = -lam_bs_c * (getPar("E2t_ccss_BJPSIV_paral") + getPar("EA2t_ccss_BJPSIV_paral")) +
                    lam_bs_u * (getPar("G2t_scs_BJPSIV_paral") + getPar("G4t_css_BJPSIV_paral"));
                    amp_paral /= lam_bs_c; // Normalize by lam_bs_c
        ampc_paral = -lamst_bs_c * (getPar("E2t_ccss_BJPSIV_paral") + getPar("EA2t_ccss_BJPSIV_paral")) +
                     lamst_bs_u * (getPar("G2t_scs_BJPSIV_paral") + getPar("G4t_css_BJPSIV_paral"));
                        ampc_paral /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_perp = -lam_bs_c * (getPar("E2t_ccss_BJPSIV_perp") + getPar("EA2t_ccss_BJPSIV_perp")) +
                   lam_bs_u * (getPar("G2t_scs_BJPSIV_perp") + getPar("G4t_css_BJPSIV_perp"));
                    amp_perp /= lam_bs_c; // Normalize by lam_bs_c
        ampc_perp = -lamst_bs_c * (getPar("E2t_ccss_BJPSIV_perp") + getPar("EA2t_ccss_BJPSIV_perp")) +
                    lamst_bs_u * (getPar("G2t_scs_BJPSIV_perp") + getPar("G4t_css_BJPSIV_perp"));
                        ampc_perp /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          -(getPar("E2t_ccss_BJPSIV_0") + getPar("EA2t_ccss_BJPSIV_0")),
                          getPar("G2t_scs_BJPSIV_0") + getPar("G4t_css_BJPSIV_0"));
        setAmplitudeParts(channel + "_paral",
                          -(getPar("E2t_ccss_BJPSIV_paral") + getPar("EA2t_ccss_BJPSIV_paral")),
                          getPar("G2t_scs_BJPSIV_paral") + getPar("G4t_css_BJPSIV_paral"));
        setAmplitudeParts(channel + "_perp",
                          -(getPar("E2t_ccss_BJPSIV_perp") + getPar("EA2t_ccss_BJPSIV_perp")),
                          getPar("G2t_scs_BJPSIV_perp") + getPar("G4t_css_BJPSIV_perp"));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bsjpsiom")
    {
        // Bs→J/ψ ω: b→c(c̄s), spectator s
        amp_0 = (lam_bs_c * (2. * getPar("EA2t_ccds_BJPSIV_0") + getPar("dP4EW_ucs_BVJPSI_0")) +
                 lam_bs_u * (getPar("EA2_ddcs_BVJPSI_0") + getPar("dP4EW_ucs_BVJPSI_0") - 2. * getPar("G4t_cds_BJPSIV_0"))) /
                sqrt(2.);
        amp_0 /= lam_bs_c; // Normalize by lam_bs_c
        ampc_0 = (lamst_bs_c * (2. * getPar("EA2t_ccds_BJPSIV_0") + getPar("dP4EW_ucs_BVJPSI_0")) +
                  lamst_bs_u * (getPar("EA2_ddcs_BVJPSI_0") + getPar("dP4EW_ucs_BVJPSI_0") - 2. * getPar("G4t_cds_BJPSIV_0"))) /
                 sqrt(2.);
        ampc_0 /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_paral = (lam_bs_c * (2. * getPar("EA2t_ccds_BJPSIV_paral") + getPar("dP4EW_ucs_BVJPSI_paral")) +
                     lam_bs_u * (getPar("EA2_ddcs_BVJPSI_paral") + getPar("dP4EW_ucs_BVJPSI_paral") - 2. * getPar("G4t_cds_BJPSIV_paral"))) /
                    sqrt(2.);
        amp_paral /= lam_bs_c; // Normalize by lam_bs_c
        ampc_paral = (lamst_bs_c * (2. * getPar("EA2t_ccds_BJPSIV_paral") + getPar("dP4EW_ucs_BVJPSI_paral")) +
                      lamst_bs_u * (getPar("EA2_ddcs_BVJPSI_paral") + getPar("dP4EW_ucs_BVJPSI_paral") - 2. * getPar("G4t_cds_BJPSIV_paral"))) /
                     sqrt(2.);
        ampc_paral /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_perp = (lam_bs_c * (2. * getPar("EA2t_ccds_BJPSIV_perp") + getPar("dP4EW_ucs_BVJPSI_perp")) +
                    lam_bs_u * (getPar("EA2_ddcs_BVJPSI_perp") + getPar("dP4EW_ucs_BVJPSI_perp") - 2. * getPar("G4t_cds_BJPSIV_perp"))) /
                   sqrt(2.);
        amp_perp /= lam_bs_c; // Normalize by lam_bs_c
        ampc_perp = (lamst_bs_c * (2. * getPar("EA2t_ccds_BJPSIV_perp") + getPar("dP4EW_ucs_BVJPSI_perp")) +
                     lamst_bs_u * (getPar("EA2_ddcs_BVJPSI_perp") + getPar("dP4EW_ucs_BVJPSI_perp") - 2. * getPar("G4t_cds_BJPSIV_perp"))) /
                    sqrt(2.);
        ampc_perp /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          (2. * getPar("EA2t_ccds_BJPSIV_0") + getPar("dP4EW_ucs_BVJPSI_0")) / sqrt(2.),
                          (getPar("EA2_ddcs_BVJPSI_0") + getPar("dP4EW_ucs_BVJPSI_0") - 2. * getPar("G4t_cds_BJPSIV_0")) / sqrt(2.));
        setAmplitudeParts(channel + "_paral",
                          (2. * getPar("EA2t_ccds_BJPSIV_paral") + getPar("dP4EW_ucs_BVJPSI_paral")) / sqrt(2.),
                          (getPar("EA2_ddcs_BVJPSI_paral") + getPar("dP4EW_ucs_BVJPSI_paral") - 2. * getPar("G4t_cds_BJPSIV_paral")) / sqrt(2.));
        setAmplitudeParts(channel + "_perp",
                          (2. * getPar("EA2t_ccds_BJPSIV_perp") + getPar("dP4EW_ucs_BVJPSI_perp")) / sqrt(2.),
                          (getPar("EA2_ddcs_BVJPSI_perp") + getPar("dP4EW_ucs_BVJPSI_perp") - 2. * getPar("G4t_cds_BJPSIV_perp")) / sqrt(2.));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bsjpsikbst0")
    {
        // Bs→J/ψ \bar{K}*: b→c(c̄d), spectator s
        amp_0 = -lam_bd_c * getPar("E2t_ccds_BJPSIV_0") - lam_bd_u * getPar("G2t_dcs_BJPSIV_0");
        amp_0 /= lam_bs_c; // Normalize by lam_bs_c
        ampc_0 = -lamst_bd_c * getPar("E2t_ccds_BJPSIV_0") - lamst_bd_u * getPar("G2t_dcs_BJPSIV_0");
        ampc_0 /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_paral = -lam_bd_c * getPar("E2t_ccds_BJPSIV_paral") - lam_bd_u * getPar("G2t_dcs_BJPSIV_paral");
        amp_paral /= lam_bs_c; // Normalize by lam_bs_c
        ampc_paral = -lamst_bd_c * getPar("E2t_ccds_BJPSIV_paral") - lamst_bd_u * getPar("G2t_dcs_BJPSIV_paral");
        ampc_paral /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_perp = -lam_bd_c * getPar("E2t_ccds_BJPSIV_perp") - lam_bd_u * getPar("G2t_dcs_BJPSIV_perp");
        amp_perp /= lam_bs_c; // Normalize by lam_bs_c
        ampc_perp = -lamst_bd_c * getPar("E2t_ccds_BJPSIV_perp") - lamst_bd_u * getPar("G2t_dcs_BJPSIV_perp");
        ampc_perp /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          -getPar("E2t_ccds_BJPSIV_0"),
                          -getPar("G2t_dcs_BJPSIV_0"));
        setAmplitudeParts(channel + "_paral",
                          -getPar("E2t_ccds_BJPSIV_paral"),
                          -getPar("G2t_dcs_BJPSIV_paral"));
        setAmplitudeParts(channel + "_perp",
                          -getPar("E2t_ccds_BJPSIV_perp"),
                          -getPar("G2t_dcs_BJPSIV_perp"));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bsjpsirho0")
    {
        // Bs→J/ψ \rho⁰: b→c(c̄s), spectator s
        amp_0 = -(lam_bs_c * getPar("dP4EW_ucs_BVJPSI_0") + lam_bs_u * (getPar("EA2_ddcs_BVJPSI_0") + getPar("dP4EW_ucs_BVJPSI_0"))) / sqrt(2.);
        amp_0 /= lam_bs_c; // Normalize by lam_bs_c
        ampc_0 = -(lamst_bs_c * getPar("dP4EW_ucs_BVJPSI_0") + lamst_bs_u * (getPar("EA2_ddcs_BVJPSI_0") + getPar("dP4EW_ucs_BVJPSI_0"))) / sqrt(2.);
        ampc_0 /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_paral = -(lam_bs_c * getPar("dP4EW_ucs_BVJPSI_paral") + lam_bs_u * (getPar("EA2_ddcs_BVJPSI_paral") + getPar("dP4EW_ucs_BVJPSI_paral"))) / sqrt(2.);
        amp_paral /= lam_bs_c; // Normalize by lam_bs_c
        ampc_paral = -(lamst_bs_c * getPar("dP4EW_ucs_BVJPSI_paral") + lamst_bs_u * (getPar("EA2_ddcs_BVJPSI_paral") + getPar("dP4EW_ucs_BVJPSI_paral"))) / sqrt(2.);
        ampc_paral /= lamst_bs_c; // Normalize by lamst_bs_c
        amp_perp = -(lam_bs_c * getPar("dP4EW_ucs_BVJPSI_perp") + lam_bs_u * (getPar("EA2_ddcs_BVJPSI_perp") + getPar("dP4EW_ucs_BVJPSI_perp"))) / sqrt(2.);
        amp_perp /= lam_bs_c; // Normalize by lam_bs_c
        ampc_perp = -(lamst_bs_c * getPar("dP4EW_ucs_BVJPSI_perp") + lamst_bs_u * (getPar("EA2_ddcs_BVJPSI_perp") + getPar("dP4EW_ucs_BVJPSI_perp"))) / sqrt(2.);
        ampc_perp /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          -getPar("dP4EW_ucs_BVJPSI_0") / sqrt(2.),
                          -(getPar("EA2_ddcs_BVJPSI_0") + getPar("dP4EW_ucs_BVJPSI_0")) / sqrt(2.));
        setAmplitudeParts(channel + "_paral",
                          -getPar("dP4EW_ucs_BVJPSI_paral") / sqrt(2.),
                          -(getPar("EA2_ddcs_BVJPSI_paral") + getPar("dP4EW_ucs_BVJPSI_paral")) / sqrt(2.));
        setAmplitudeParts(channel + "_perp",
                          -getPar("dP4EW_ucs_BVJPSI_perp") / sqrt(2.),
                          -(getPar("EA2_ddcs_BVJPSI_perp") + getPar("dP4EW_ucs_BVJPSI_perp")) / sqrt(2.));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bdjpsiom")
    {
        // Bd→J/ψ ω: b→c(c̄d), spectator d
        amp_0 = (lam_bd_c * (getPar("E2t_ccdd_BJPSIV_0") + 2. * getPar("EA2t_ccdd_BJPSIV_0") + getPar("dP4EW_ucd_BVJPSI_0")) +
                 lam_bd_u * (getPar("EA2_ddcd_BVJPSI_0") + getPar("dP4EW_ucd_BVJPSI_0") - getPar("G2t_dcd_BJPSIV_0") - 2. * getPar("G4t_cdd_BJPSIV_0"))) /
                sqrt(2.);
                amp_0 /= lam_bd_c; // Normalize by lam_bd_c
        ampc_0 = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_0") + 2. * getPar("EA2t_ccdd_BJPSIV_0") + getPar("dP4EW_ucd_BVJPSI_0")) +
                  lamst_bd_u * (getPar("EA2_ddcd_BVJPSI_0") + getPar("dP4EW_ucd_BVJPSI_0") - getPar("G2t_dcd_BJPSIV_0") - 2. * getPar("G4t_cdd_BJPSIV_0"))) /
                 sqrt(2.);
                    ampc_0 /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_paral = (lam_bd_c * (getPar("E2t_ccdd_BJPSIV_paral") + 2. * getPar("EA2t_ccdd_BJPSIV_paral") + getPar("dP4EW_ucd_BVJPSI_paral")) +
                     lam_bd_u * (getPar("EA2_ddcd_BVJPSI_paral") + getPar("dP4EW_ucd_BVJPSI_paral") - getPar("G2t_dcd_BJPSIV_paral") - 2. * getPar("G4t_cdd_BJPSIV_paral"))) /
                    sqrt(2.);
                    amp_paral /= lam_bd_c; // Normalize by lam_bd_c
        ampc_paral = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_paral") + 2. * getPar("EA2t_ccdd_BJPSIV_paral") + getPar("dP4EW_ucd_BVJPSI_paral")) +
                      lamst_bd_u * (getPar("EA2_ddcd_BVJPSI_paral") + getPar("dP4EW_ucd_BVJPSI_paral") - getPar("G2t_dcd_BJPSIV_paral") - 2. * getPar("G4t_cdd_BJPSIV_paral"))) /
                     sqrt(2.);
                        ampc_paral /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_perp = (lam_bd_c * (getPar("E2t_ccdd_BJPSIV_perp") + 2. * getPar("EA2t_ccdd_BJPSIV_perp") + getPar("dP4EW_ucd_BVJPSI_perp")) +
                    lam_bd_u * (getPar("EA2_ddcd_BVJPSI_perp") + getPar("dP4EW_ucd_BVJPSI_perp") - getPar("G2t_dcd_BJPSIV_perp") - 2. * getPar("G4t_cdd_BJPSIV_perp"))) /
                   sqrt(2.);
                        amp_perp /= lam_bd_c; // Normalize by lam_bd_c
        ampc_perp = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_perp") + 2. * getPar("EA2t_ccdd_BJPSIV_perp") + getPar("dP4EW_ucd_BVJPSI_perp")) +
                     lamst_bd_u * (getPar("EA2_ddcd_BVJPSI_perp") + getPar("dP4EW_ucd_BVJPSI_perp") - getPar("G2t_dcd_BJPSIV_perp") - 2. * getPar("G4t_cdd_BJPSIV_perp"))) /
                    sqrt(2.);
                        ampc_perp /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          (getPar("E2t_ccdd_BJPSIV_0") + 2. * getPar("EA2t_ccdd_BJPSIV_0") + getPar("dP4EW_ucd_BVJPSI_0")) / sqrt(2.),
                          (getPar("EA2_ddcd_BVJPSI_0") + getPar("dP4EW_ucd_BVJPSI_0") - getPar("G2t_dcd_BJPSIV_0") - 2. * getPar("G4t_cdd_BJPSIV_0")) / sqrt(2.));
        setAmplitudeParts(channel + "_paral",
                          (getPar("E2t_ccdd_BJPSIV_paral") + 2. * getPar("EA2t_ccdd_BJPSIV_paral") + getPar("dP4EW_ucd_BVJPSI_paral")) / sqrt(2.),
                          (getPar("EA2_ddcd_BVJPSI_paral") + getPar("dP4EW_ucd_BVJPSI_paral") - getPar("G2t_dcd_BJPSIV_paral") - 2. * getPar("G4t_cdd_BJPSIV_paral")) / sqrt(2.));
        setAmplitudeParts(channel + "_perp",
                          (getPar("E2t_ccdd_BJPSIV_perp") + 2. * getPar("EA2t_ccdd_BJPSIV_perp") + getPar("dP4EW_ucd_BVJPSI_perp")) / sqrt(2.),
                          (getPar("EA2_ddcd_BVJPSI_perp") + getPar("dP4EW_ucd_BVJPSI_perp") - getPar("G2t_dcd_BJPSIV_perp") - 2. * getPar("G4t_cdd_BJPSIV_perp")) / sqrt(2.));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bdjpsikst0")
    {
        // Bd→J/ψ K*: b→c(c̄s), spectator d
        amp_0 = lam_bs_c * getPar("E2t_ccsd_BJPSIV_0") - lam_bs_u * getPar("G2t_scd_BJPSIV_0");
        amp_0 /= lam_bd_c; // Normalize by lam_bd_c 
        ampc_0 = lamst_bs_c * getPar("E2t_ccsd_BJPSIV_0") - lamst_bs_u * getPar("G2t_scd_BJPSIV_0");
        ampc_0 /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_paral = lam_bs_c * getPar("E2t_ccsd_BJPSIV_paral") - lam_bs_u * getPar("G2t_scd_BJPSIV_paral");
        amp_paral /= lam_bd_c; // Normalize by lam_bd_c
        ampc_paral = lamst_bs_c * getPar("E2t_ccsd_BJPSIV_paral") - lamst_bs_u * getPar("G2t_scd_BJPSIV_paral");
        ampc_paral /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_perp = lam_bs_c * getPar("E2t_ccsd_BJPSIV_perp") - lam_bs_u * getPar("G2t_scd_BJPSIV_perp");
        amp_perp /= lam_bd_c; // Normalize by lam_bd_c
        ampc_perp = lamst_bs_c * getPar("E2t_ccsd_BJPSIV_perp") - lamst_bs_u * getPar("G2t_scd_BJPSIV_perp");
        ampc_perp /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          getPar("E2t_ccsd_BJPSIV_0"),
                          -getPar("G2t_scd_BJPSIV_0"));
        setAmplitudeParts(channel + "_paral",
                          getPar("E2t_ccsd_BJPSIV_paral"),
                          -getPar("G2t_scd_BJPSIV_paral"));
        setAmplitudeParts(channel + "_perp",
                          getPar("E2t_ccsd_BJPSIV_perp"),
                          -getPar("G2t_scd_BJPSIV_perp"));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bdjpsirho0")
    {
        // Bd→J/ψ ρ: b→c(c̄d), spectator d
        amp_0 = (lam_bd_c * (getPar("E2t_ccdd_BJPSIV_0") + getPar("dP4EW_ucd_BVJPSI_0")) -
                 lam_bd_u * (getPar("EA2_ddcd_BVJPSI_0") + getPar("dP4EW_ucd_BVJPSI_0") + getPar("G2t_dcd_BJPSIV_0"))) /
                sqrt(2.);
                    amp_0 /= lam_bd_c; // Normalize by lam_bd_c
        ampc_0 = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_0") + getPar("dP4EW_ucd_BVJPSI_0")) -
                  lamst_bd_u * (getPar("EA2_ddcd_BVJPSI_0") + getPar("dP4EW_ucd_BVJPSI_0") + getPar("G2t_dcd_BJPSIV_0"))) /
                 sqrt(2.);
                    ampc_0 /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_paral = (lam_bd_c * (getPar("E2t_ccdd_BJPSIV_paral") + getPar("dP4EW_ucd_BVJPSI_paral")) -
                     lam_bd_u * (getPar("EA2_ddcd_BVJPSI_paral") + getPar("dP4EW_ucd_BVJPSI_paral") + getPar("G2t_dcd_BJPSIV_paral"))) /
                    sqrt(2.);
                    amp_paral /= lam_bd_c; // Normalize by lam_bd_c
        ampc_paral = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_paral") + getPar("dP4EW_ucd_BVJPSI_paral")) -
                      lamst_bd_u * (getPar("EA2_ddcd_BVJPSI_paral") + getPar("dP4EW_ucd_BVJPSI_paral") + getPar("G2t_dcd_BJPSIV_paral"))) /
                     sqrt(2.);
                        ampc_paral /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_perp = (lam_bd_c * (getPar("E2t_ccdd_BJPSIV_perp") + getPar("dP4EW_ucd_BVJPSI_perp")) -
                    lam_bd_u * (getPar("EA2_ddcd_BVJPSI_perp") + getPar("dP4EW_ucd_BVJPSI_perp") + getPar("G2t_dcd_BJPSIV_perp"))) /
                   sqrt(2.);
                    amp_perp /= lam_bd_c; // Normalize by lam_bd_c
        ampc_perp = (lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_perp") + getPar("dP4EW_ucd_BVJPSI_perp")) -
                     lamst_bd_u * (getPar("EA2_ddcd_BVJPSI_perp") + getPar("dP4EW_ucd_BVJPSI_perp") + getPar("G2t_dcd_BJPSIV_perp"))) /
                    sqrt(2.);
                        ampc_perp /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          (getPar("E2t_ccdd_BJPSIV_0") + getPar("dP4EW_ucd_BVJPSI_0")) / sqrt(2.),
                          -(getPar("EA2_ddcd_BVJPSI_0") + getPar("dP4EW_ucd_BVJPSI_0") + getPar("G2t_dcd_BJPSIV_0")) / sqrt(2.));
        setAmplitudeParts(channel + "_paral",
                          (getPar("E2t_ccdd_BJPSIV_paral") + getPar("dP4EW_ucd_BVJPSI_paral")) / sqrt(2.),
                          -(getPar("EA2_ddcd_BVJPSI_paral") + getPar("dP4EW_ucd_BVJPSI_paral") + getPar("G2t_dcd_BJPSIV_paral")) / sqrt(2.));
        setAmplitudeParts(channel + "_perp",
                          (getPar("E2t_ccdd_BJPSIV_perp") + getPar("dP4EW_ucd_BVJPSI_perp")) / sqrt(2.),
                          -(getPar("EA2_ddcd_BVJPSI_perp") + getPar("dP4EW_ucd_BVJPSI_perp") + getPar("G2t_dcd_BJPSIV_perp")) / sqrt(2.));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bdjpsiphi")
    {
        // Bd→J/ψ \phi: b→c(c̄d), spectator d
        amp_0 = -lam_bd_c * getPar("EA2t_ccsd_BJPSIV_0") - lam_bd_u * getPar("G4t_csd_BJPSIV_0");
        ampc_0 = -lamst_bd_c * getPar("EA2t_ccsd_BJPSIV_0") - lamst_bd_u * getPar("G4t_csd_BJPSIV_0");
        amp_paral = -lam_bd_c * getPar("EA2t_ccsd_BJPSIV_paral") - lam_bd_u * getPar("G4t_csd_BJPSIV_paral");
        ampc_paral = -lamst_bd_c * getPar("EA2t_ccsd_BJPSIV_paral") - lamst_bd_u * getPar("G4t_csd_BJPSIV_paral");
        amp_perp = -lam_bd_c * getPar("EA2t_ccsd_BJPSIV_perp") - lam_bd_u * getPar("G4t_csd_BJPSIV_perp");
        ampc_perp = -lamst_bd_c * getPar("EA2t_ccsd_BJPSIV_perp") - lamst_bd_u * getPar("G4t_csd_BJPSIV_perp");
        amp_0 /= lam_bd_c; // Normalize by lam_bd_c
        ampc_0 /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_paral /= lam_bd_c; // Normalize by lam_bd_c
        ampc_paral /= lamst_bd_c; // Normalize by lamst_bd_c
        amp_perp /= lam_bd_c; // Normalize by lam_bd_c
        ampc_perp /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          -getPar("EA2t_ccsd_BJPSIV_0"),
                          -getPar("G4t_csd_BJPSIV_0"));
        setAmplitudeParts(channel + "_paral",
                          -getPar("EA2t_ccsd_BJPSIV_paral"),
                          -getPar("G4t_csd_BJPSIV_paral"));
        setAmplitudeParts(channel + "_perp",
                          -getPar("EA2t_ccsd_BJPSIV_perp"),
                          -getPar("G4t_csd_BJPSIV_perp"));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bpjpsirhop")
    {
        // B⁺→J/ψ ρ⁺: b→c(c̄d), spectator u
        amp_0 = lam_bd_c * (getPar("E2t_ccdd_BJPSIV_0") + getPar("dP2EW_dcu_BJPSIV_0")) +
                lam_bd_u * (getPar("EA1_ddcd_BVJPSI_0") + getPar("dP2EW_dcu_BJPSIV_0") - getPar("G2t_dcd_BJPSIV_0"));
        ampc_0 = lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_0") + getPar("dP2EW_dcu_BJPSIV_0")) +
                 lamst_bd_u * (getPar("EA1_ddcd_BVJPSI_0") + getPar("dP2EW_dcu_BJPSIV_0") - getPar("G2t_dcd_BJPSIV_0"));
        amp_paral = lam_bd_c * (getPar("E2t_ccdd_BJPSIV_paral") + getPar("dP2EW_dcu_BJPSIV_paral")) +
                    lam_bd_u * (getPar("EA1_ddcd_BVJPSI_paral") + getPar("dP2EW_dcu_BJPSIV_paral") - getPar("G2t_dcd_BJPSIV_paral"));
        ampc_paral = lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_paral") + getPar("dP2EW_dcu_BJPSIV_paral")) +
                     lamst_bd_u * (getPar("EA1_ddcd_BVJPSI_paral") + getPar("dP2EW_dcu_BJPSIV_paral") - getPar("G2t_dcd_BJPSIV_paral"));
        amp_perp = lam_bd_c * (getPar("E2t_ccdd_BJPSIV_perp") + getPar("dP2EW_dcu_BJPSIV_perp")) +
                   lam_bd_u * (getPar("EA1_ddcd_BVJPSI_perp") + getPar("dP2EW_dcu_BJPSIV_perp") - getPar("G2t_dcd_BJPSIV_perp"));
        ampc_perp = lamst_bd_c * (getPar("E2t_ccdd_BJPSIV_perp") + getPar("dP2EW_dcu_BJPSIV_perp")) +
                    lamst_bd_u * (getPar("EA1_ddcd_BVJPSI_perp") + getPar("dP2EW_dcu_BJPSIV_perp") - getPar("G2t_dcd_BJPSIV_perp"));
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          getPar("E2t_ccdd_BJPSIV_0") + getPar("dP2EW_dcu_BJPSIV_0"),
                          getPar("EA1_ddcd_BVJPSI_0") + getPar("dP2EW_dcu_BJPSIV_0") - getPar("G2t_dcd_BJPSIV_0"));
        setAmplitudeParts(channel + "_paral",
                          getPar("E2t_ccdd_BJPSIV_paral") + getPar("dP2EW_dcu_BJPSIV_paral"),
                          getPar("EA1_ddcd_BVJPSI_paral") + getPar("dP2EW_dcu_BJPSIV_paral") - getPar("G2t_dcd_BJPSIV_paral"));
        setAmplitudeParts(channel + "_perp",
                          getPar("E2t_ccdd_BJPSIV_perp") + getPar("dP2EW_dcu_BJPSIV_perp"),
                          getPar("EA1_ddcd_BVJPSI_perp") + getPar("dP2EW_dcu_BJPSIV_perp") - getPar("G2t_dcd_BJPSIV_perp"));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bpjpsikstp")
    {
        // B⁺→J/ψ K*⁺: b→c(c̄s), spectator u
        amp_0 = lam_bs_c * (getPar("E2t_ccsd_BJPSIV_0") + getPar("dP2EW_scu_BJPSIV_0")) +
                lam_bs_u * (getPar("EA1_sdcd_BVJPSI_0") + getPar("dP2EW_scu_BJPSIV_0") - getPar("G2t_scd_BJPSIV_0"));
        ampc_0 = lamst_bs_c * (getPar("E2t_ccsd_BJPSIV_0") + getPar("dP2EW_scu_BJPSIV_0")) +
                 lamst_bs_u * (getPar("EA1_sdcd_BVJPSI_0") + getPar("dP2EW_scu_BJPSIV_0") - getPar("G2t_scd_BJPSIV_0"));
        amp_paral = lam_bs_c * (getPar("E2t_ccsd_BJPSIV_paral") + getPar("dP2EW_scu_BJPSIV_paral")) +
                    lam_bs_u * (getPar("EA1_sdcd_BVJPSI_paral") + getPar("dP2EW_scu_BJPSIV_paral") - getPar("G2t_scd_BJPSIV_paral"));
        ampc_paral = lamst_bs_c * (getPar("E2t_ccsd_BJPSIV_paral") + getPar("dP2EW_scu_BJPSIV_paral")) +
                     lamst_bs_u * (getPar("EA1_sdcd_BVJPSI_paral") + getPar("dP2EW_scu_BJPSIV_paral") - getPar("G2t_scd_BJPSIV_paral"));
        amp_perp = lam_bs_c * (getPar("E2t_ccsd_BJPSIV_perp") + getPar("dP2EW_scu_BJPSIV_perp")) +
                   lam_bs_u * (getPar("EA1_sdcd_BVJPSI_perp") + getPar("dP2EW_scu_BJPSIV_perp") - getPar("G2t_scd_BJPSIV_perp"));
        ampc_perp = lamst_bs_c * (getPar("E2t_ccsd_BJPSIV_perp") + getPar("dP2EW_scu_BJPSIV_perp")) +
                    lamst_bs_u * (getPar("EA1_sdcd_BVJPSI_perp") + getPar("dP2EW_scu_BJPSIV_perp") - getPar("G2t_scd_BJPSIV_perp"));
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel + "_0",
                          getPar("E2t_ccsd_BJPSIV_0") + getPar("dP2EW_scu_BJPSIV_0"),
                          getPar("EA1_sdcd_BVJPSI_0") + getPar("dP2EW_scu_BJPSIV_0") - getPar("G2t_scd_BJPSIV_0"));
        setAmplitudeParts(channel + "_paral",
                          getPar("E2t_ccsd_BJPSIV_paral") + getPar("dP2EW_scu_BJPSIV_paral"),
                          getPar("EA1_sdcd_BVJPSI_paral") + getPar("dP2EW_scu_BJPSIV_paral") - getPar("G2t_scd_BJPSIV_paral"));
        setAmplitudeParts(channel + "_perp",
                          getPar("E2t_ccsd_BJPSIV_perp") + getPar("dP2EW_scu_BJPSIV_perp"),
                          getPar("EA1_sdcd_BVJPSI_perp") + getPar("dP2EW_scu_BJPSIV_perp") - getPar("G2t_scd_BJPSIV_perp"));
        amplitude_map[channel + "_0"] = make_pair(amp_0, ampc_0);
        amplitude_map[channel + "_paral"] = make_pair(amp_paral, ampc_paral);
        amplitude_map[channel + "_perp"] = make_pair(amp_perp, ampc_perp);
    }
    else if (channel == "Bsdspdsm")
    {
        // b → c(c̄s), spectator s
        amp = lam_bs_c * (getPar("E1t_sccs_BDDb") + getPar("A2t_cscs_BDbD")) - lam_bs_u * (getPar("G1t_scs_BDDb") + getPar("G3t_css_BDDb"));
        amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = lamst_bs_c * (getPar("E1t_sccs_BDDb") + getPar("A2t_cscs_BDbD")) - lamst_bs_u * (getPar("G1t_scs_BDDb") + getPar("G3t_css_BDDb"));
        ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E1t_sccs_BDDb") + getPar("A2t_cscs_BDbD"),
                          -(getPar("G1t_scs_BDDb") + getPar("G3t_css_BDDb")));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsdpdsm")
    {    //OSS:BUG?? qui prima ci stava: amp = lam_bd_c * (getPar("E1t_dccs_BDDb")) - lam_bs_u * (getPar("G1t_dcs_BDDb")); 
        // b → c(c̄d), spectator s
        amp = lam_bd_c * (getPar("E1t_dccs_BDDb")) - lam_bd_u * (getPar("G1t_dcs_BDDb"));
        amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = lamst_bd_c * (getPar("E1t_dccs_BDDb")) - lamst_bd_u * (getPar("G1t_dcs_BDDb"));
        ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E1t_dccs_BDDb"),
                          -getPar("G1t_dcs_BDDb"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsdpdm")
    {
        // b → c(c̄s), spectator s
        amp = lam_bs_c * (getPar("A2t_cdcs_BDbD")) - lam_bs_u * (getPar("G3t_cds_BDDb"));
        amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = lamst_bs_c * (getPar("A2t_cdcs_BDbD")) - lamst_bs_u * (getPar("G3t_cds_BDDb"));
        ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("A2t_cdcs_BDbD"),
                          -getPar("G3t_cds_BDDb"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bsd0d0b")
    {
        // b → c(c̄s), spectator s
        amp = -lam_bs_c * (getPar("A2t_cdcs_BDbD") + getPar("dP3EW_ucs_BDbD")) -
              lam_bs_u * (getPar("A2_dcds_BDDb") + getPar("dP3EW_ucs_BDbD") - getPar("G3t_cds_BDDb"));
        amp /= lam_bs_c; // Normalize by lam_bs_c
        ampc = -lamst_bs_c * (getPar("A2t_cdcs_BDbD") + getPar("dP3EW_ucs_BDbD")) -
               lamst_bs_u * (getPar("A2_dcds_BDDb") + getPar("dP3EW_ucs_BDbD") - getPar("G3t_cds_BDDb"));
        ampc /= lamst_bs_c; // Normalize by lamst_bs_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          -(getPar("A2t_cdcs_BDbD") + getPar("dP3EW_ucs_BDbD")),
                          -(getPar("A2_dcds_BDDb") + getPar("dP3EW_ucs_BDbD") - getPar("G3t_cds_BDDb")));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bddspdsm")
    {
        // b → c(c̄d), spectator d
        amp = lam_bd_c * (getPar("A2t_cscd_BDbD")) - lam_bd_u * (getPar("G3t_csd_BDDb"));
        amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = lamst_bd_c * (getPar("A2t_cscd_BDbD")) - lamst_bd_u * (getPar("G3t_csd_BDDb"));
        ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("A2t_cscd_BDbD"),
                          -getPar("G3t_csd_BDDb"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bddspdm")
    {
        // b → c(c̄s), spectator d
        amp = lam_bs_c * (getPar("E1t_sccd_BDDb")) - lam_bs_u * (getPar("G1t_scd_BDDb"));
        amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = lamst_bs_c * (getPar("E1t_sccd_BDDb")) - lamst_bs_u * (getPar("G1t_scd_BDDb"));
        ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E1t_sccd_BDDb"),
                          -getPar("G1t_scd_BDDb"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bddpdm")
    {
        // b → c(c̄d), spectator d
        amp = lam_bd_c * (getPar("E1t_dccd_BDDb") + getPar("A2t_cdcd_BDbD")) -
              lam_bd_u * (getPar("G1t_dcd_BDDb") + getPar("G3t_cdd_BDDb"));
        amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc = lamst_bd_c * (getPar("E1t_dccd_BDDb") + getPar("A2t_cdcd_BDbD")) -
               lamst_bd_u * (getPar("G1t_dcd_BDDb") + getPar("G3t_cdd_BDDb"));
        ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E1t_dccd_BDDb") + getPar("A2t_cdcd_BDbD"),
                          -(getPar("G1t_dcd_BDDb") + getPar("G3t_cdd_BDDb")));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bdd0d0b")
    {
        // b → c(c̄d), spectator d
        amp = -lam_bd_c * (getPar("A2t_cdcd_BDbD") + getPar("dP3EW_ucd_BDbD")) -
              lam_bd_u * (getPar("A2_dcdd_BDDb") + getPar("dP3EW_ucd_BDbD") - getPar("G3t_cdd_BDDb"));
        ampc = -lamst_bd_c * (getPar("A2t_cdcd_BDbD") + getPar("dP3EW_ucd_BDbD")) -
               lamst_bd_u * (getPar("A2_dcdd_BDDb") + getPar("dP3EW_ucd_BDbD") - getPar("G3t_cdd_BDDb"));
        amp /= lam_bd_c; // Normalize by lam_bd_c
        ampc /= lamst_bd_c; // Normalize by lamst_bd_c
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          -(getPar("A2t_cdcd_BDbD") + getPar("dP3EW_ucd_BDbD")),
                          -(getPar("A2_dcdd_BDDb") + getPar("dP3EW_ucd_BDbD") - getPar("G3t_cdd_BDDb")));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bpdpd0b")
    {
        // b → c(c̄d), spectator u
        amp = +lam_bd_c * (getPar("E1t_dccd_BDDb") + getPar("dP1EW_dcu_BDDb")) +
              lam_bd_u * (getPar("A1_dcdd_BDDb") + getPar("dP1EW_dcu_BDDb") - getPar("G1t_dcd_BDDb"));
        ampc = +lamst_bd_c * (getPar("E1t_dccd_BDDb") + getPar("dP1EW_dcu_BDDb")) +
               lamst_bd_u * (getPar("A1_dcdd_BDDb") + getPar("dP1EW_dcu_BDDb") - getPar("G1t_dcd_BDDb"));
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E1t_dccd_BDDb") + getPar("dP1EW_dcu_BDDb"),
                          getPar("A1_dcdd_BDDb") + getPar("dP1EW_dcu_BDDb") - getPar("G1t_dcd_BDDb"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else if (channel == "Bpdspd0b")
    {
        // b → c(c̄s), spectator u
        amp = +lam_bs_c * (getPar("E1t_sccd_BDDb") + getPar("dP1EW_scu_BDDb")) +
              lam_bs_u * (getPar("A1_scdd_BDDb") + getPar("dP1EW_scu_BDDb") - getPar("G1t_scd_BDDb"));
        ampc = +lamst_bs_c * (getPar("E1t_sccd_BDDb") + getPar("dP1EW_scu_BDDb")) +
               lamst_bs_u * (getPar("A1_scdd_BDDb") + getPar("dP1EW_scu_BDDb") - getPar("G1t_scd_BDDb"));
        // Leading (CKM-dominant) and subleading (CKM-suppressed) hadronic
        // brackets:  A = lambda_c * leading + lambda_u * subleading
        setAmplitudeParts(channel,
                          getPar("E1t_sccd_BDDb") + getPar("dP1EW_scu_BDDb"),
                          getPar("A1_scdd_BDDb") + getPar("dP1EW_scu_BDDb") - getPar("G1t_scd_BDDb"));
        amplitude_map[channel] = make_pair(amp, ampc);
    }
    else
    {
        cout << "WARNING: amplitude for channel " << channel << " not found in compute_decay_amplitudes" << endl;
    }
}

// Fix the hadronic parameters themselves. Each shared EWP amplitude has
// the same value in the lambda_c and lambda_u brackets of both CP partners.
void goldenmodesB_indSU3::FixPureSubleading()
{
    if (!flagBJPSIP || !flagBJPSIV || !flagBDDb || flagMinimal || !flagFullPriorRanges)
        throw std::runtime_error("FixPureSubleading requires full PVD and full prior ranges");
    std::vector<std::string> bases = {
        "A1_dcdd_BDDb",
        "A1_scdd_BDDb",
        "A2_dcdd_BDDb",
        "A2_dcds_BDDb",
        "EA1_ddcd_BPJPSI",
        "EA1_ddcd_BVJPSI_0",
        "EA1_ddcd_BVJPSI_paral",
        "EA1_ddcd_BVJPSI_perp",
        "EA1_sdcd_BPJPSI",
        "EA1_sdcd_BVJPSI_0",
        "EA1_sdcd_BVJPSI_paral",
        "EA1_sdcd_BVJPSI_perp",
        "EA2_ddcd_BPJPSI",
        "EA2_ddcd_BVJPSI_0",
        "EA2_ddcd_BVJPSI_paral",
        "EA2_ddcd_BVJPSI_perp",
        "EA2_ddcs_BPJPSI",
        "EA2_ddcs_BVJPSI_0",
        "EA2_ddcs_BVJPSI_paral",
        "EA2_ddcs_BVJPSI_perp",
        "G1t_dcd_BDDb",
        "G1t_dcs_BDDb",
        "G1t_scd_BDDb",
        "G1t_scs_BDDb",
        "G2t_dcd_BJPSIP",
        "G2t_dcd_BJPSIV_0",
        "G2t_dcd_BJPSIV_paral",
        "G2t_dcd_BJPSIV_perp",
        "G2t_dcs_BJPSIP",
        "G2t_dcs_BJPSIV_0",
        "G2t_dcs_BJPSIV_paral",
        "G2t_dcs_BJPSIV_perp",
        "G2t_scd_BJPSIP",
        "G2t_scd_BJPSIV_0",
        "G2t_scd_BJPSIV_paral",
        "G2t_scd_BJPSIV_perp",
        "G2t_scs_BJPSIP",
        "G2t_scs_BJPSIV_0",
        "G2t_scs_BJPSIV_paral",
        "G2t_scs_BJPSIV_perp",
        "G3t_cdd_BDDb",
        "G3t_cds_BDDb",
        "G3t_csd_BDDb",
        "G3t_css_BDDb",
        "G4t_cdd_BJPSIP",
        "G4t_cdd_BJPSIV_0",
        "G4t_cdd_BJPSIV_paral",
        "G4t_cdd_BJPSIV_perp",
        "G4t_cds_BJPSIP",
        "G4t_cds_BJPSIV_0",
        "G4t_cds_BJPSIV_paral",
        "G4t_cds_BJPSIV_perp",
        "G4t_csd_BJPSIP",
        "G4t_csd_BJPSIV_0",
        "G4t_csd_BJPSIV_paral",
        "G4t_csd_BJPSIV_perp",
        "G4t_css_BJPSIP",
        "G4t_css_BJPSIV_0",
        "G4t_css_BJPSIV_paral",
        "G4t_css_BJPSIV_perp",
    };
    bases.insert(bases.end(), ewpParamBaseNames.begin(), ewpParamBaseNames.end());
    for (const auto& base : bases) {
        for (const auto& suffix : {"_abs", "_arg"}) {
            const std::string name = base + suffix;
            auto& p = GetParameter(name);
            if (p.GetLowerLimit() > 0. || p.GetUpperLimit() < 0.)
                throw std::runtime_error("Zero outside declared range: " + name);
            p.Fix(0.);
            if (!p.Fixed() || p.GetFixedValue() != 0.)
                throw std::runtime_error("Failed to fix " + name);
        }
    }
    zeroSubleading = true;
    // Histograms were booked in the constructor, before the restriction.
    for (const auto& channel : channels) {
        if (!hasZeroSignal(channel)) continue;
        for (const auto* prefix : {"C_", "S_", "DeltaS_", "FullPenguinRatio_"})
            histos.removeH1D(prefix + channel);
    }
}

goldenmodesB_indSU3::~goldenmodesB_indSU3()
{
    // Ensure any dynamically allocated resources are properly cleaned
    // delete histos;  // Uncomment if histos is dynamically allocated
}

//-----------------------------------------------------------
// Helper function to parse a decay channel name
pair<string, pair<string, string>>
goldenmodesB_indSU3::parseChannel(const string &channel) const
{
    // Identify the B meson part
    string bMeson;
    if (channel.rfind("Bp", 0) == 0)
    {
        bMeson = "Bp";
    }
    else if (channel.rfind("Bd", 0) == 0)
    {
        bMeson = "Bd";
    }
    else if (channel.rfind("Bs", 0) == 0)
    {
        bMeson = "Bs";
    }
    else
    {
        throw runtime_error("Error in parseChannel: Unknown B meson in channel: " + channel);
    }

    string remaining = channel.substr(bMeson.length());

    // Check if it's a J/psi channel or a DD channel
    const string jpsiIdentifier = "jpsi";
    if (remaining.rfind(jpsiIdentifier, 0) == 0)
    {
        // J/psi channel: B→J/ψ X
        // Extract the second final-state meson
        remaining = remaining.substr(jpsiIdentifier.length());
        string meson2;

        // Look for a valid meson name in mesonMasses
                // Look for a valid meson name in mesonMasses.
        // Important: match the longest key first, otherwise e.g.
        // "rho0" may be parsed as "rh", and "etap" as "eta".
        vector<string> mesonKeys;
        mesonKeys.reserve(mesonMasses.size());

        for (const auto &meson : mesonMasses)
        {
            mesonKeys.push_back(meson.first);
        }

        sort(mesonKeys.begin(), mesonKeys.end(),
             [](const string &a, const string &b)
             {
                 return a.size() > b.size();
             });

        for (const auto &key : mesonKeys)
        {
            if (remaining.rfind(key, 0) == 0)
            {
                meson2 = key;
                break;
            }
        }
        if (meson2.empty())
        {
            throw runtime_error("Error in parseChannel: Unable to parse second final-state meson in channel: " + channel);
        }

        return {bMeson, {jpsiIdentifier, meson2}};
    }
    else
    {
        // DD channel: B→D X or B→Ds X
        // Parse the two D mesons from the remaining string
        string meson1, meson2;

        // Try to match known D meson patterns (order matters - check longer patterns first)
        if (remaining.rfind("dspdsm", 0) == 0)
        {
            meson1 = "dsp";
            meson2 = "dsm";
        }
        else if (remaining.rfind("dspd0b", 0) == 0)
        {
            meson1 = "dsp";
            meson2 = "d0b";
        }
        else if (remaining.rfind("dspdm", 0) == 0)
        {
            meson1 = "dsp";
            meson2 = "dm";
        }
        else if (remaining.rfind("dpdsm", 0) == 0)
        {
            meson1 = "dp";
            meson2 = "dsm";
        }
        else if (remaining.rfind("dpd0b", 0) == 0)
        {
            meson1 = "dp";
            meson2 = "d0b";
        }
        else if (remaining.rfind("dpdm", 0) == 0)
        {
            meson1 = "dp";
            meson2 = "dm";
        }
        else if (remaining.rfind("d0d0b", 0) == 0)
        {
            meson1 = "d0";
            meson2 = "d0b";
        }
        else
        {
            throw runtime_error("Error in parseChannel: Unable to parse DD channel: " + channel);
        }

        return {bMeson, {meson1, meson2}};
    }
}

//----------------------------------------------------------
// Getter for B meson lifetime
double goldenmodesB_indSU3::getBMesonLifetime(const string &bMeson) const
{
    static const unordered_map<string, double> lifetimes = {
        {"Bp", tau_Bp},
        {"Bd", tau_Bd},
        {"Bs", tau_Bs}};

    auto it = lifetimes.find(bMeson);
    if (it != lifetimes.end())
    {
        return it->second;
    }

    throw runtime_error("Error in getBMesonLifetime: Unknown B meson '" + bMeson + "'");
}

//----------------------------------------------------------
// Getter for B meson mass
double goldenmodesB_indSU3::getBMesonMass(const string &bMeson) const
{
    static const unordered_map<string, double> masses = {
        {"Bp", m_Bp},
        {"Bd", m_Bd},
        {"Bs", m_Bs}};

    auto it = masses.find(bMeson);
    if (it != masses.end())
    {
        return it->second;
    }

    throw runtime_error("Error in getBMesonMass: Unknown B meson '" + bMeson + "'");
}

double goldenmodesB_indSU3::CalculateBR(TComplex amplitude, TComplex amplitude_conj, const string &channel) const
{
    // Parse the channel to extract meson components
    auto parsed = parseChannel(channel);
    const string &bMeson = parsed.first;
    const string &meson1 = parsed.second.first;
    const string &meson2 = parsed.second.second;

    // Get the masses of the decaying B meson and final-state mesons
    double m_B = getBMesonMass(bMeson);
    double m1 = mesonMasses.at(meson1);
    double m2 = mesonMasses.at(meson2);

    // Ensure physical kinematics: prevent sqrt of a negative number
    double mass_term1 = (m_B * m_B - (m1 + m2) * (m1 + m2));
    double mass_term2 = (m_B * m_B - (m1 - m2) * (m1 - m2));

    if (mass_term1 < 0 || mass_term2 < 0)
    {
        throw runtime_error("Error in CalculateBR: Kinematically forbidden decay for channel " + channel);
    }

    // Compute the magnitude of the final-state momentum
    double p = sqrt(mass_term1 * mass_term2) / (2.0 * m_B);

    // add the CKM factor we divided out in the amplitude calculation
    if (bMeson == "Bd")
    {
        amplitude *= lam_bd_c; // Use lam_bd_c for Bd decays
        amplitude_conj *= lamst_bd_c; // Use lamst_bd_c for conjugate amplitude
    }
    else if (bMeson == "Bs")
    {
        amplitude *= lam_bs_c; // Use lam_bs_c for Bs decays
        amplitude_conj *= lamst_bs_c; // Use lamst_bs_c for conjugate amplitude
    }

    // Compute the CP-averaged decay width (Γ)
    double decay_width = (G_F * G_F / (32.0 * M_PI * h_t)) * (p / (m_B * m_B)) * (0.5 * (amplitude.Rho2() + amplitude_conj.Rho2()));

    // Compute the branching ratio using the B meson's lifetime
    double lifetime = getBMesonLifetime(bMeson);
    double BR = decay_width * lifetime;

    // Apply symmetry factor for identical particles in the final state
    if (meson1 == meson2)
    {
        BR *= 0.5;
    }

    return BR;
}

// -----------------------------------------------------------------------
// Function to calculate A_CP asymmetry
double goldenmodesB_indSU3::CalculateAcp(const TComplex &amplitude, const TComplex &conjugate_amplitude) const
{
    // Ensure amplitudes are non-zero to avoid division errors
    double A2 = amplitude.Rho2();
    double Abar2 = conjugate_amplitude.Rho2();

    if (A2 + Abar2 == 0)
    {
        cerr << "Warning: CalculateAcp - Both amplitudes are zero, returning 0." << endl;
        return 0.0;
    }

    // Compute A_CP
    return (Abar2 - A2) / (A2 + Abar2);
}

// ---------------------------------------------------------------------
// Function to calculate direct CP violation parameter C
double goldenmodesB_indSU3::CalculateC(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel)
{
    // Parse the channel to determine the B meson type
    auto parsed = parseChannel(channel);
    string bMeson = parsed.first;

    // Having factored out the right CKM element in the amplitude calculation, here we just have 2beta or 2betas plus possible NP phase

    TComplex q_p = (bMeson == "Bd") ? TComplex::Exp(TComplex(0, - getParameterValue("myphid"))) : TComplex::Exp(TComplex(0, getParameterValue("myphis")));

    // Special case for K0s and K0l channels: apply q/p_KS, taking into account that the minus sign for the KL is compensated by the CP eigenvalue
    if (channel == "Bdjpsik0s" || channel == "Bdjpsik0l")
    {
        q_p *= ckm.get_q_p_KS(); // Multiply by q/p for K0 mixing
    }
    else if (channel == "Bsjpsik0s" || channel == "Bsjpsik0l")
    {
        q_p /= ckm.get_q_p_KS(); // Multiply by p/q for K0 mixing
    }

    // // Get CP eigenvalue for the channel (ensure it exists)
    // if (cpEigenvalue.find(channel) == cpEigenvalue.end())
    // {
    //     throw runtime_error("Error: CalculateC - CP eigenvalue missing for channel: " + channel);
    // }
    // double eta = cpEigenvalue.at(channel);

    // Compute λ (lambda) = η * (q/p) * (A_conjugate / A)
    if (amplitude.Rho() == 0)
    {
        cerr << "Error: CalculateC - Zero amplitude for " << channel << ", division by zero detected." << endl;
        return 0.0; // Return safe value instead of crashing
    }

    TComplex lambda = q_p * (conjugate_amplitude / amplitude);

    // Compute C observable: C = (1 - |λ|^2) / (1 + |λ|^2)
    double mod_lambda_squared = lambda.Rho2();
    return (1.0 - mod_lambda_squared) / (1.0 + mod_lambda_squared);
}

// ---------------------------------------------------------------------
// Function to calculate CP violation parameter S and Delta S
pair<double, double> goldenmodesB_indSU3::CalculateS(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel)
{
    // Parse the channel to determine the B meson type
    auto parsed = parseChannel(channel);
    string bMeson = parsed.first;

    bool isBd = (bMeson == "Bd");

    // Having factored out the right CKM element in the amplitude calculation, here we just have 2beta or 2betas plus possible NP phase
    TComplex q_p =
        isBd
        ? TComplex::Exp(TComplex(0., -getParameterValue("myphid")))
        : TComplex::Exp(TComplex(0., -getParameterValue("myphis")));

    // Special case for K0s and K0l channels (apply q/p_KS)
    if (channel == "Bdjpsik0s" || channel == "Bdjpsik0l")
    {
        q_p *= ckm.get_q_p_KS(); // Multiply by q/p for K0 mixing
    }
    else if (channel == "Bsjpsik0s" || channel == "Bsjpsik0l")
    {
        q_p /= ckm.get_q_p_KS(); // Multiply by p/q for K0 mixing
    }

    // // Get CP eigenvalue for the channel (ensure it exists)
    // if (cpEigenvalue.find(channel) == cpEigenvalue.end())
    // {
    //     throw runtime_error("Error: CalculateS - CP eigenvalue missing for channel: " + channel);
    // }
    // double eta = cpEigenvalue.at(channel);

    // Compute λ (lambda) = η * (q/p) * (A_conjugate / A)
    if (amplitude.Rho() == 0)
    {
        cerr << "Error: CalculateS - Zero amplitude for " << channel << ", division by zero detected." << endl;
        return make_pair(0., 0.); // Return safe value instead of crashing
    }

    TComplex lambda = q_p * (conjugate_amplitude / amplitude);

    // Compute S observable: S = 2 Im(λ) / (1 + |λ|^2)
    //perche ci sta un meno qua???
    double mod_lambda_squared = lambda.Rho2();
    double S = -(2.0 * lambda.Im()) / (1.0 + mod_lambda_squared);
    //double DeltaS = isBd ? S - sin(getParameterValue("myphid")) : S + sin(getParameterValue("myphis"));
    double DeltaS =
        S - sin(isBd
                    ? getParameterValue("myphid")
                    : getParameterValue("myphis"));

    return make_pair(S, DeltaS);
}

tuple<double, double, double> goldenmodesB_indSU3::CalculatePhiAndLambda(const TComplex &amplitude, const TComplex &conjugate_amplitude, const string &channel)
{
    // Ensure the amplitude is nonzero to avoid division by zero
    if (amplitude.Rho() == 0)
    {
        // Return sentinel values: C=0, S=0, |lambda|=1 — LogLikelihood will
        // naturally penalise this point via the data. This avoids a crash when
        // MCMC chains are initialised at symmetric midpoints (amplitude == 0).
      //bug??
        return {0., 1., 0.};
      // return {0., 0., 1.};
    }

    // Parse the channel to determine the B meson type
    auto parsed = parseChannel(channel);
    string bMeson = parsed.first;

    bool isBd = (bMeson == "Bd");

    // Having factored out the right CKM element in the amplitude calculation, here we just have 2beta or 2betas plus possible NP phase.
    //TComplex q_p = isBd ? TComplex::Exp(TComplex(0, - getParameterValue("myphid"))) : TComplex::Exp(TComplex(0, getParameterValue("myphis")));
    
    //double sign = -1.;

    // Compute lambda = (q/p) * (A_cp / A_conj)
    //TComplex lambda = q_p * (conjugate_amplitude / amplitude);

    // Compute |lambda|
   // double mod_lambda = lambda.Rho();

    // Compute phi = sign * arg(lambda)
   // double phi = sign * lambda.Theta();

    // cout << "Channel: " << channel << ", reference angle: " << (isBd ? 2.*ckm.get_beta() : -2.*ckm.get_betas()) << ", calculated phi: " << phi << ", |lambda|: " << mod_lambda << endl;

   // return make_tuple(phi, mod_lambda, phi - (isBd ? getParameterValue("myphid") : getParameterValue("myphis")));
    const double mixingPhase =
        isBd ? getParameterValue("myphid")
             : getParameterValue("myphis");

    TComplex q_p =
        TComplex::Exp(TComplex(0., -mixingPhase));

    TComplex lambda =
        q_p * (conjugate_amplitude / amplitude);

    double mod_lambda = lambda.Rho();
    double phi = -lambda.Theta();
    double delta_phi = WrapAngle(phi - mixingPhase);

    return std::make_tuple(phi, mod_lambda, delta_phi);
}

// pair<vector<string>, string> goldenmodesB_indSU3::extractChannelFromCorrKey(const string &corr_key)
// {
//     vector<string> channels;
//     string experiment;

//     if (corr_key.rfind("CS_", 0) == 0)
//     {
//         // Format: "CS_channel_exp"
//         size_t underscore = corr_key.find("_", 3);
//         if (underscore != string::npos)
//         {
//             channels.push_back(corr_key.substr(3, underscore - 3)); // Extract channel
//             experiment = corr_key.substr(underscore + 1);           // Extract experiment
//         }
//     }
//     else if (corr_key.rfind("ACP_", 0) == 0)
//     {
//         // Format: "ACP_channel1_channel2_exp"
//         size_t first_underscore = corr_key.find("_", 4);
//         size_t second_underscore = corr_key.find("_", first_underscore + 1);
//         if (first_underscore != string::npos && second_underscore != string::npos)
//         {
//             channels.push_back(corr_key.substr(4, first_underscore - 4));
//             channels.push_back(corr_key.substr(first_underscore + 1, second_underscore - first_underscore - 1));
//             experiment = corr_key.substr(second_underscore + 1);
//         }
//     }
//     else if (corr_key.rfind("phi_lambda_", 0) == 0)
//     {
//         // Format: "phi_lambda_channel_exp"
//         size_t underscore = corr_key.find("_", 11);
//         if (underscore != string::npos)
//         {
//             channels.push_back(corr_key.substr(11, underscore - 11));
//             experiment = corr_key.substr(underscore + 1);
//         }
//     }
//     else if (corr_key.rfind("phi_", 0) == 0)
//     {
//         // Format: "phi_channel_exp"
//         size_t underscore = corr_key.find("_", 4);
//         if (underscore != string::npos)
//         {
//             channels.push_back(corr_key.substr(4, underscore - 4));
//             experiment = corr_key.substr(underscore + 1);
//         }
//     }
//     else if (corr_key.rfind("polarization_", 0) == 0)
//     {
//         // Format: "polarization_channel_exp"
//         size_t underscore = corr_key.find("_", 13);
//         if (underscore != string::npos)
//         {
//             channels.push_back(corr_key.substr(13, underscore - 13));
//             experiment = corr_key.substr(underscore + 1);
//         }
//     }
//     else
//     {
//         cerr << "Warning!! Unknown key format: " << corr_key << endl;
//     }

//     return {channels, experiment};
// }

map<string, double> goldenmodesB_indSU3::CalculatePolarizations(
    pair<TComplex, TComplex> &amplitude_0, pair<TComplex, TComplex> &amplitude_paral, pair<TComplex, TComplex> &amplitude_perp)
{
    map<string, double> polarization_pars;

    // Get decay amplitudes
    TComplex amp_0 = amplitude_0.first;
    TComplex amp_paral = amplitude_paral.first;
    TComplex amp_perp = amplitude_perp.first;
    TComplex conj_amp_0 = amplitude_0.second;
    TComplex conj_amp_paral = amplitude_paral.second;
    TComplex conj_amp_perp = amplitude_perp.second;

    // Calculate squared amplitudes
    double abs2_A0 = amp_0.Rho2();
    double abs2_Aparal = amp_paral.Rho2();
    double abs2_Aperp = amp_perp.Rho2();
    double abs2_conjA0 = conj_amp_0.Rho2();
    double abs2_conjAparal = conj_amp_paral.Rho2();
    double abs2_conjAperp = conj_amp_perp.Rho2();

    // CP-averaged norms
    double norm_A0 = 0.5 * (abs2_A0 + abs2_conjA0);
    double norm_Aparal = 0.5 * (abs2_Aparal + abs2_conjAparal);
    double norm_Aperp = 0.5 * (abs2_Aperp + abs2_conjAperp);

    double norm_amp = norm_A0 + norm_Aparal + norm_Aperp;

    // Calculate CP-averaged polarization fractions
    double f_0 = norm_A0 / norm_amp;
    double f_perp = norm_Aperp / norm_amp;
    double f_paral = norm_Aparal / norm_amp;

    // Calculate CP-averaged relative phases
    //ADDED DEBUG
    double delta_paral_B = WrapAngle(amp_paral.Theta() - amp_0.Theta());
    double delta_perp_B  = WrapAngle(amp_perp.Theta()  - amp_0.Theta());

    double delta_paral_Bbar = WrapAngle(conj_amp_paral.Theta() - conj_amp_0.Theta());
    double delta_perp_Bbar  = WrapAngle(conj_amp_perp.Theta()  - conj_amp_0.Theta());

    double delta_paral = WrapAngle(CircularMean2(delta_paral_B, delta_paral_Bbar));
    double delta_perp  = WrapAngle(CircularMean2(delta_perp_B,  delta_perp_Bbar));

    // Store the results in the map
    polarization_pars["f_0"] = f_0;
    polarization_pars["f_perp"] = f_perp;
    polarization_pars["f_paral"] = f_paral;
    polarization_pars["delta_paral"] = delta_paral;
    polarization_pars["delta_perp"] = delta_perp;

    return polarization_pars;
}

double goldenmodesB_indSU3::Calculate_UncorrelatedObservables(map<string, pair<TComplex, TComplex>> &amplitude_map)
{
    double ll_uncorr = 0.0; // Initialize log-likelihood contribution

    pair<TComplex, TComplex> amp_pair;
    pair<TComplex, TComplex> amp0_pair;
    pair<TComplex, TComplex> ampparal_pair;
    pair<TComplex, TComplex> ampperp_pair;
    for (const auto &channel : channels)
    {

        bool is_vector_channel = find(vectorMesonChannels.begin(), vectorMesonChannels.end(), channel) != vectorMesonChannels.end(); // is a vector meson channel
        // cout << "Calculating uncorrelated observables for channel: " << channel << (is_vector_channel ? " which is a vector channel " : "") << endl;
        if (is_vector_channel)
        {
            auto it0 = amplitude_map.find(channel + "_0");
            auto itparal = amplitude_map.find(channel + "_paral");
            auto itperp = amplitude_map.find(channel + "_perp");
            if (it0 == amplitude_map.end() || itparal == amplitude_map.end() || itperp == amplitude_map.end())
            {
                cerr << "Warning: Polarized amplitudes not found for " << channel << endl;
                continue;
            }
            amp0_pair = it0->second;
            ampparal_pair = itparal->second;
            ampperp_pair = itperp->second;
        }
        else
        {
            auto it = amplitude_map.find(channel);
            if (it == amplitude_map.end())
            {
                cerr << "Warning: Amplitude not found for channel " << channel << " in Calculate_UncorrelatedObservables" << endl;
                continue;
            }
            amp_pair = it->second;
        }

        // **Compute ACP, C, and S only if they exist in meas and are not already computed**
        if (meas.find("ACP" + channel) != meas.end())
        {
            double acp;
            if (is_vector_channel)
            {
                // Compute average over polarizations for ACP
                double acp_0 = (obs.find("ACP_" + channel + "_0") != obs.end()) ? obs["ACP_" + channel + "_0"] : CalculateAcp(amp0_pair.first, amp0_pair.second);
                double acp_paral = (obs.find("ACP_" + channel + "_paral") != obs.end()) ? obs["ACP_" + channel + "_paral"] : CalculateAcp(ampparal_pair.first, ampparal_pair.second);
                double acp_perp = (obs.find("ACP_" + channel + "_perp") != obs.end()) ? obs["ACP_" + channel + "_perp"] : CalculateAcp(ampperp_pair.first, ampperp_pair.second);
                auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                acp = acp_0 * polfracs["f_0"] + acp_paral * polfracs["f_paral"] + acp_perp * polfracs["f_perp"];
            }
            else
            {
                acp = (obs.find("ACP_" + channel) != obs.end()) ? obs["ACP_" + channel] : CalculateAcp(amp_pair.first, amp_pair.second);
            }
            obs["ACP_" + channel] = acp;

            double observed = meas.at("ACP" + channel).getMean();
            double uncertainty = meas.at("ACP" + channel).getSigma();
            double diff = acp - observed;
            ll_uncorr += ForecastGaussian("ACP" + channel, diff, uncertainty);
        }

        if (meas.find("C" + channel) != meas.end())
        {
            double c;
            if (is_vector_channel)
            {
                // Compute average over polarizations for C
                double c_0 = (obs.find("C_" + channel + "_0") != obs.end()) ? obs["C_" + channel + "_0"] : CalculateC(amp0_pair.first, amp0_pair.second, channel);
                double c_paral = (obs.find("C_" + channel + "_paral") != obs.end()) ? obs["C_" + channel + "_paral"] : CalculateC(ampparal_pair.first, ampparal_pair.second, channel);
                double c_perp = (obs.find("C_" + channel + "_perp") != obs.end()) ? obs["C_" + channel + "_perp"] : CalculateC(ampperp_pair.first, ampperp_pair.second, channel);
                auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                c = c_0 * polfracs["f_0"] + c_paral * polfracs["f_paral"] + c_perp * polfracs["f_perp"];
            }
            else
            {
                c = (obs.find("C_" + channel) != obs.end()) ? obs["C_" + channel] : CalculateC(amp_pair.first, amp_pair.second, channel);
            }
            obs["C_" + channel] = c;

            double observed = meas.at("C" + channel).getMean();
            double uncertainty = meas.at("C" + channel).getSigma();
            double diff = c - observed;
            ll_uncorr += ForecastGaussian("C" + channel, diff, uncertainty);
        }

        if (meas.find("S" + channel) != meas.end())
        {
            double s, delta_s;
            if (is_vector_channel)
            {
                // Compute average over polarizations for S
                auto s_0 = (obs.find("S_" + channel + "_0") != obs.end() && obs.find("DeltaS_" + channel + "_0") != obs.end()) ? make_pair(obs["S_" + channel + "_0"], obs["DeltaS_" + channel + "_0"]) : CalculateS(amp0_pair.first, amp0_pair.second, channel);
                auto s_paral = (obs.find("S_" + channel + "_paral") != obs.end() && obs.find("DeltaS_" + channel + "_paral") != obs.end()) ? make_pair(obs["S_" + channel + "_paral"], obs["DeltaS_" + channel + "_paral"]) : CalculateS(ampparal_pair.first, ampparal_pair.second, channel);
                auto s_perp = (obs.find("S_" + channel + "_perp") != obs.end() && obs.find("DeltaS_" + channel + "_perp") != obs.end()) ? make_pair(obs["S_" + channel + "_perp"], obs["DeltaS_" + channel + "_perp"]) : CalculateS(ampperp_pair.first, ampperp_pair.second, channel);
                auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                s = s_0.first * polfracs["f_0"] + s_paral.first * polfracs["f_paral"] + s_perp.first * polfracs["f_perp"];
                delta_s = s_0.second * polfracs["f_0"] + s_paral.second * polfracs["f_paral"] + s_perp.second * polfracs["f_perp"];
            }
            else
            {
                auto s_pair = (obs.find("S" + channel) != obs.end() && obs.find("DeltaS" + channel) != obs.end()) ? make_pair(obs["S" + channel], obs["DeltaS" + channel]) : CalculateS(amp_pair.first, amp_pair.second, channel);
                s = s_pair.first;
                delta_s = s_pair.second;
            }
            obs["S_" + channel] = s;
            obs["DeltaS_" + channel] = delta_s;
            //            cout << "Channel: " << channel << " S: " << obs["S_" + channel] << " DeltaS: " << obs["DeltaS_" + channel] << endl;

            double observed = meas.at("S" + channel).getMean();
            double uncertainty = meas.at("S" + channel).getSigma();
            double diff = s - observed;
            ll_uncorr += ForecastGaussian("S" + channel, diff, uncertainty);
        }

        // **Compute and store branching ratios if they exist in meas**

        string br_obsKey;
        string br_measKey;
        string channel_for_br = channel;
        double br_predicted = 0.0;
        if (is_vector_channel)
        {
            br_obsKey = "BR_" + channel;
            br_measKey = "BR" + channel;
            // For vector meson channels, use the sum over polarizations for BR
            br_predicted += (obs.find("BR_" + channel + "_0") != obs.end()) ? obs["BR_" + channel + "_0"] : CalculateBR(amp0_pair.first, amp0_pair.second, channel);
            br_predicted += (obs.find("BR_" + channel + "_paral") != obs.end()) ? obs["BR_" + channel + "_paral"] : CalculateBR(ampparal_pair.first, ampparal_pair.second, channel);
            br_predicted += (obs.find("BR_" + channel + "_perp") != obs.end()) ? obs["BR_" + channel + "_perp"] : CalculateBR(ampperp_pair.first, ampperp_pair.second, channel);
        }
        else
        {
            if (channel == "Bdjpsik0s" || channel == "Bdjpsik0l")
            {
                br_obsKey = "BR_Bdjpsik0";
                br_measKey = "BRBdjpsik0";
                channel_for_br = "Bdjpsik0";             // Use the non-rotated state for BR
                amp_pair = amplitude_map.at("Bdjpsik0"); // Use the non-rotated state for BR
            }
            else
            {
                br_obsKey = "BR_" + channel;
                br_measKey = "BR" + channel;
            }
            br_predicted = (obs.find(br_obsKey) != obs.end()) ? obs[br_obsKey] : CalculateBR(amp_pair.first, amp_pair.second, channel_for_br);
        }
        obs[br_obsKey] = br_predicted;

         if (meas.find(br_measKey) != meas.end()
            && channel != "Bdjpsik0s"
            && channel != "Bdjpsik0l")
        {
            double observed = meas.at(br_measKey).getMean();
            double uncertainty = meas.at(br_measKey).getSigma();
            double diff = br_predicted - observed;
            ll_uncorr += ForecastGaussian(br_measKey, diff, uncertainty);
        }

        // Fractions and relative phases are undefined for a vanishing rate.
        if (is_vector_channel && !hasZeroSignal(channel))
        {
            auto pol_params = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
            obs["f_0_" + channel]       = pol_params.at("f_0");
            obs["f_paral_" + channel]   = pol_params.at("f_paral");
            obs["f_perp_" + channel]    = pol_params.at("f_perp");
            obs["delta_paral_" + channel] = pol_params.at("delta_paral");
            obs["delta_perp_" + channel]  = pol_params.at("delta_perp");

            for (const string &frac_key : {"f_0_" + channel, "f_paral_" + channel, "f_perp_" + channel})
            {
                if (meas.find(frac_key) != meas.end())
                {
                    double observed    = meas.at(frac_key).getMean();
                    double uncertainty = meas.at(frac_key).getSigma();
                    double diff = obs.at(frac_key) - observed;
                    ll_uncorr += ForecastGaussian(frac_key, diff, uncertainty);
                }
            }

            // Phase differences relative to delta_0 (i.e. delta_paral and delta_perp)
            string delta_paral_key = "delta_paral_" + channel;
            if (meas.find(delta_paral_key) != meas.end())
            {
                double observed    = meas.at(delta_paral_key).getMean();
                double uncertainty = meas.at(delta_paral_key).getSigma();
		// double diff = obs.at("delta_paral_" + channel) - observed;
		double diff = AngleDiff(obs.at("delta_paral_" + channel), observed);
                ll_uncorr += ForecastGaussian(delta_paral_key, diff, uncertainty, true);
            }
            string delta_perp_key = "delta_perp_" + channel;
            if (meas.find(delta_perp_key) != meas.end())
            {
                double observed    = meas.at(delta_perp_key).getMean();
                double uncertainty = meas.at(delta_perp_key).getSigma();
		// double diff = obs.at("delta_perp_" + channel) - observed;
		double diff = AngleDiff(obs.at("delta_perp_" + channel), observed);
                ll_uncorr += ForecastGaussian(delta_perp_key, diff, uncertainty, true);
            }
        }
    }

    // **Handle BR Ratios (`R_`)**
    vector<pair<string, pair<string, string>>> br_ratios = {
        {"R_Bpjpsipp_Bpjpsikp", {"Bpjpsipp", "Bpjpsikp"}},
        {"R_Bdjpsiom_Bdjpsirho0", {"Bdjpsiom", "Bdjpsirho0"}},
        {"R_Bdjpsikst_Bdjpsik0", {"Bdjpsikst0", "Bdjpsik0"}},
        {"R_Bdjpsieta_Bsjpsieta", {"Bdjpsieta", "Bsjpsieta"}},
        {"R_Bdjpsietap_Bsjpsietap", {"Bdjpsietap", "Bsjpsietap"}},
        {"R_Bdjpsietap_Bdjpsieta", {"Bdjpsietap", "Bdjpsieta"}},
        {"R_Bsjpsieta_Bsjpsiphi", {"Bsjpsieta", "Bsjpsiphi"}},
        {"R_Bsjpsietap_Bsjpsieta", {"Bsjpsietap", "Bsjpsieta"}},
        {"R_Bsjpsietap_Bsjpsiphi", {"Bsjpsietap", "Bsjpsiphi"}},
        {"R_Bsdpdm_Bddpdm", {"Bsdpdm", "Bddpdm"}},
        {"R_Bsdpdsm_Bddspdm", {"Bsdpdsm", "Bddspdm"}},
        {"R_Bsd0d0b_Bpdspd0b", {"Bsd0d0b", "Bpdspd0b"}}};

    for (const auto &[ratioKey, rchannels] : br_ratios)
    {
        if (find(channels.begin(), channels.end(), rchannels.first) == channels.end() ||
            find(channels.begin(), channels.end(), rchannels.second) == channels.end())
        {
            continue; // Skip if either channel is not in the list
        }
        double BR1 = 0.0;
	    double BR2 = 0.0;
        bool is_vector_channel1 = find(vectorMesonChannels.begin(), vectorMesonChannels.end(), rchannels.first) != vectorMesonChannels.end();  // channel1 is a vector meson channel
        bool is_vector_channel2 = find(vectorMesonChannels.begin(), vectorMesonChannels.end(), rchannels.second) != vectorMesonChannels.end(); // channel2 is a vector meson channel
        if (is_vector_channel1)
        {
            if (obs.find("BR_" + rchannels.first + "_0") != obs.end() &&
                obs.find("BR_" + rchannels.first + "_paral") != obs.end() &&
                obs.find("BR_" + rchannels.first + "_perp") != obs.end())
            {
                BR1 = obs["BR_" + rchannels.first + "_0"];
                BR1 += obs["BR_" + rchannels.first + "_paral"];
                BR1 += obs["BR_" + rchannels.first + "_perp"];
            }
            else
            {
                // Compute BR from amplitudes if not already computed
                auto it0 = amplitude_map.find(rchannels.first + "_0");
                auto itparal = amplitude_map.find(rchannels.first + "_paral");
                auto itperp = amplitude_map.find(rchannels.first + "_perp");
                if (it0 == amplitude_map.end() || itparal == amplitude_map.end() || itperp == amplitude_map.end())
                {
                    cerr << "Warning: Polarized amplitudes not found for " << rchannels.first << endl;
                    continue;
                }
                obs["BR_" + rchannels.first + "_0"] = CalculateBR(it0->second.first, it0->second.second, rchannels.first);
                BR1 += obs["BR_" + rchannels.first + "_0"];
                obs["BR_" + rchannels.first + "_paral"] = CalculateBR(itparal->second.first, itparal->second.second, rchannels.first);
                BR1 += obs["BR_" + rchannels.first + "_paral"];
                obs["BR_" + rchannels.first + "_perp"] = CalculateBR(itperp->second.first, itperp->second.second, rchannels.first);
                BR1 += obs["BR_" + rchannels.first + "_perp"];
            }
        }
        else if (obs.find("BR_" + rchannels.first) != obs.end())
        {
            // cout << "Using precomputed BR for " << rchannels.first << " equal to " << obs["BR_" + rchannels.first] << endl;
            BR1 = obs["BR_" + rchannels.first];
        }
        else
        {
            if (amplitude_map.find(rchannels.first) != amplitude_map.end())
                obs["BR_" + rchannels.first] = CalculateBR(amplitude_map.at(rchannels.first).first, amplitude_map.at(rchannels.first).second, rchannels.first);
  
            else
            {
                cerr << "Warning: Polarized amplitudes not found for " << rchannels.first << endl;
                continue;
            }
        }
        if (is_vector_channel2)
        {
            if (obs.find("BR_" + rchannels.second + "_0") != obs.end() &&
                obs.find("BR_" + rchannels.second + "_paral") != obs.end() &&
                obs.find("BR_" + rchannels.second + "_perp") != obs.end())
            {
                BR2 = obs["BR_" + rchannels.second + "_0"];
                BR2 += obs["BR_" + rchannels.second + "_paral"];
                BR2 += obs["BR_" + rchannels.second + "_perp"];
            }
            else
            {
                // Compute BR from amplitudes if not already computed
                auto it0 = amplitude_map.find(rchannels.second + "_0");
                auto itparal = amplitude_map.find(rchannels.second + "_paral");
                auto itperp = amplitude_map.find(rchannels.second + "_perp");
                if (it0 == amplitude_map.end() || itparal == amplitude_map.end() || itperp == amplitude_map.end())
                {
                    cerr << "Warning: Polarized amplitudes not found for " << rchannels.second << endl;
                    continue;
                }
                obs["BR_" + rchannels.second + "_0"] = CalculateBR(it0->second.first, it0->second.second, rchannels.second);
                BR2 += obs["BR_" + rchannels.second + "_0"];
                obs["BR_" + rchannels.second + "_paral"] = CalculateBR(itparal->second.first, itparal->second.second, rchannels.second);
                BR2 += obs["BR_" + rchannels.second + "_paral"];
                obs["BR_" + rchannels.second + "_perp"] = CalculateBR(itperp->second.first, itperp->second.second, rchannels.second);
                BR2 += obs["BR_" + rchannels.second + "_perp"];
            }
        }
        else if (obs.find("BR_" + rchannels.second) != obs.end())
        {
            // cout << "Using precomputed BR for " << rchannels.second << " equal to " << obs["BR_" + rchannels.second] << endl;
            BR2 = obs["BR_" + rchannels.second];
        }
        else
        {
            if (amplitude_map.find(rchannels.second) != amplitude_map.end())
                obs["BR_" + rchannels.second] = CalculateBR(amplitude_map.at(rchannels.second).first, amplitude_map.at(rchannels.second).second, rchannels.second);
            else
            {
                cerr << "Warning: Polarized amplitudes not found for " << rchannels.second << endl;
                continue;
            }
            BR2 = obs["BR_" + rchannels.second];
        }
        if (BR1 != 0 && BR2 != 0)
        {
            double R_predicted = BR1 / BR2;
            obs[ratioKey] = R_predicted;

            if (meas.find(ratioKey) != meas.end())
            {
                double observed = meas.at(ratioKey).getMean();
                double uncertainty = meas.at(ratioKey).getSigma();
                double diff = R_predicted - observed;
                ll_uncorr += ForecastGaussian(ratioKey, diff, uncertainty);
            }
        }
        else
        {
            cerr << "Error: zero BR in " << ratioKey << ": " << BR1 << " / " << BR2 << endl;
        }
    }

    // **Handle Delta A (`deltaA_`)**
    // Format: {ratioKey, {channel1, channel2}} - using channel names, not ACP keys
    vector<pair<string, pair<string, string>>> deltaA_ratios = {
        {"deltaA_Bpjpsipp_Bpjpsikp", {"Bpjpsipp", "Bpjpsikp"}}};

    for (const auto &[deltaAKey, channelPair] : deltaA_ratios)
    {
        if (find(channels.begin(), channels.end(), channelPair.first) == channels.end() ||
            find(channels.begin(), channels.end(), channelPair.second) == channels.end())
        {
            continue; // Skip if either channel is not in the list
        }
        string acp_key1 = "ACP_" + channelPair.first;
        string acp_key2 = "ACP_" + channelPair.second;

        double ACP1 = 0;
	    double ACP2 = 0;
        if (obs.find(acp_key1) != obs.end())
        {
            ACP1 = obs[acp_key1];
        }
        else
        {
            auto it = amplitude_map.find(channelPair.first);
            if (it == amplitude_map.end())
            {
                cerr << "Warning: Amplitude not found for " << channelPair.first << " in deltaA calculation" << endl;
                continue;
            }
            obs[acp_key1] = CalculateAcp(it->second.first, it->second.second);
            ACP1 = obs[acp_key1];
        }
        if (obs.find(acp_key2) != obs.end())
        {
            ACP2 = obs[acp_key2];
        }
        else
        {
            auto it = amplitude_map.find(channelPair.second);
            if (it == amplitude_map.end())
            {
                cerr << "Warning: Amplitude not found for " << channelPair.second << " in deltaA calculation" << endl;
                continue;
            }
            obs[acp_key2] = CalculateAcp(it->second.first, it->second.second);
            ACP2 = obs[acp_key2];
        }

        double deltaA_predicted = ACP1 - ACP2;
        obs[deltaAKey] = deltaA_predicted;

        if (meas.find(deltaAKey) != meas.end())
        {
            double observed = meas.at(deltaAKey).getMean();
            double uncertainty = meas.at(deltaAKey).getSigma();
            double diff = deltaA_predicted - observed;
            ll_uncorr += ForecastGaussian(deltaAKey, diff, uncertainty);
        }
    }

    // **Handle cross-channel Bdjpsiom/Bdjpsirho0 phase differences and amplitude ratios**
    if (find(channels.begin(), channels.end(), "Bdjpsiom") != channels.end() &&
        find(channels.begin(), channels.end(), "Bdjpsirho0") != channels.end())
    {
        auto it0_om    = amplitude_map.find("Bdjpsiom_0");
        auto itpa_om   = amplitude_map.find("Bdjpsiom_paral");
        auto itpe_om   = amplitude_map.find("Bdjpsiom_perp");
        auto it0_rho   = amplitude_map.find("Bdjpsirho0_0");
        auto itpa_rho  = amplitude_map.find("Bdjpsirho0_paral");
        auto itpe_rho  = amplitude_map.find("Bdjpsirho0_perp");

        if (it0_om  != amplitude_map.end() && itpa_om  != amplitude_map.end() && itpe_om  != amplitude_map.end() &&
            it0_rho != amplitude_map.end() && itpa_rho != amplitude_map.end() && itpe_rho != amplitude_map.end())
        {
            // CP-averaged phases for each polarization and channel
            auto cpPhase = [this](const pair<TComplex, TComplex> &p) {
	            return WrapAngle(CircularMean2(p.first.Theta(), p.second.Theta()));
	        };
            // CP-averaged squared norms
            auto cpNorm = [](const pair<TComplex, TComplex> &p) {
                return 0.5 * (p.first.Rho2() + p.second.Rho2());
            };

            double phase_0_om   = cpPhase(it0_om->second);
            double phase_pa_om  = cpPhase(itpa_om->second);
            double phase_pe_om  = cpPhase(itpe_om->second);
            double phase_0_rho  = cpPhase(it0_rho->second);
            double phase_pe_rho = cpPhase(itpe_rho->second);

            double norm_0_om  = cpNorm(it0_om->second);
            double norm_pa_om = cpNorm(itpa_om->second);
            double norm_pe_om = cpNorm(itpe_om->second);
            double norm_0_rho = cpNorm(it0_rho->second);

            // Phase differences
            struct { string key; double value; } phase_diffs[] = {
                {"delta_0_Bdjpsiom-delta_0_Bdjpsirho0",           AngleDiff(phase_0_om, phase_0_rho)},
                {"delta_paral_Bdjpsiom-delta_0_Bdjpsirho0",       AngleDiff(phase_pa_om, phase_0_rho)},
                {"delta_perp_Bdjpsiom-delta_perp_Bdjpsirho0",     AngleDiff(phase_pe_om, phase_pe_rho)},
            };
            for (const auto &pd : phase_diffs)
            {
                obs[pd.key] = pd.value;
                if (meas.find(pd.key) != meas.end())
                {
                    double observed    = meas.at(pd.key).getMean();
                    double uncertainty = meas.at(pd.key).getSigma();
		    // double diff = pd.value - observed;
		    double diff = AngleDiff(pd.value, observed);
                    ll_uncorr += ForecastGaussian(pd.key, diff, uncertainty, true);
                }
            }

            // Amplitude ratios (CP-averaged magnitudes, no phase space or CKM factors)
            if (norm_0_rho > 0.)
            {
                struct { string key; double value; } amp_ratios[] = {
                    {"A_0_Bdjpsiom_over_A_0_Bdjpsirho0",    sqrt(norm_0_om  / norm_0_rho)},
                    {"A_paral_Bdjpsiom_over_A_0_Bdjpsirho0", sqrt(norm_pa_om / norm_0_rho)},
                    {"A_perp_Bdjpsiom_over_A_0_Bdjpsirho0",  sqrt(norm_pe_om / norm_0_rho)},
                };
                for (const auto &ar : amp_ratios)
                {
                    obs[ar.key] = ar.value;
                    if (meas.find(ar.key) != meas.end())
                    {
                        double observed    = meas.at(ar.key).getMean();
                        double uncertainty = meas.at(ar.key).getSigma();
                        double diff = ar.value - observed;
                        ll_uncorr += ForecastGaussian(ar.key, diff, uncertainty);
                    }
                }
            }
        }
    }

    // **Handle ACP of polarization fractions and phases for Bdjpsikst0**
    if (find(channels.begin(), channels.end(), "Bdjpsikst0") != channels.end())
    {
        auto it0   = amplitude_map.find("Bdjpsikst0_0");
        auto itpa  = amplitude_map.find("Bdjpsikst0_paral");
        auto itpe  = amplitude_map.find("Bdjpsikst0_perp");

        if (it0 != amplitude_map.end() && itpa != amplitude_map.end() && itpe != amplitude_map.end())
        {
            // B amplitudes (.first) and Bbar amplitudes (.second)
            double norm_B    = it0->second.first.Rho2()  + itpa->second.first.Rho2()  + itpe->second.first.Rho2();
            double norm_Bbar = it0->second.second.Rho2() + itpa->second.second.Rho2() + itpe->second.second.Rho2();

            double f_paral_B    = itpa->second.first.Rho2()  / norm_B;
            double f_paral_Bbar = itpa->second.second.Rho2() / norm_Bbar;
            double f_perp_B     = itpe->second.first.Rho2()  / norm_B;
            double f_perp_Bbar  = itpe->second.second.Rho2() / norm_Bbar;

            double delta_paral_B    = AngleDiff(itpa->second.first.Theta(), it0->second.first.Theta());
            double delta_paral_Bbar = AngleDiff(itpa->second.second.Theta(), it0->second.second.Theta());
            double delta_perp_B     = AngleDiff(itpe->second.first.Theta(), it0->second.first.Theta());
            double delta_perp_Bbar  = AngleDiff(itpe->second.second.Theta(), it0->second.second.Theta());

            // The asymmetry is a ratio in the published phase chart, not an angle.
            // Lift both tag phases before forming either the numerator or the denominator.
            // The lift jumps by 2pi at center +- pi, i.e. at delta ~ +0.20 for the
            // parallel tag (center -2.94) and delta ~ -0.20 for the perpendicular tag
            // (center +2.94), next to where the denominator vanishes. The LHCb phases
            // (sigma ~ 0.03) put that region ~100 sigma from the data, so the jump is
            // harmless; tests/likelihood_weight_models.cpp pins its position.
            const auto phaseAsymmetry = [this](double phase, double barPhase, double center) {
                const double b = center + AngleDiff(phase, center);
                const double bbar = center + AngleDiff(barPhase, center);
                return (bbar - b) / (bbar + b);
            };

            struct { string key; double value; } acp_pols[] = {
                {"ACP_fparal_Bdjpsikst0",       (f_paral_Bbar    - f_paral_B)    / (f_paral_Bbar    + f_paral_B)},
                {"ACP_fperp_Bdjpsikst0",        (f_perp_Bbar     - f_perp_B)     / (f_perp_Bbar     + f_perp_B)},
                {"ACP_delta_paral_Bdjpsikst0",  phaseAsymmetry(delta_paral_B, delta_paral_Bbar, bdKstarParallelCenter)},
                {"ACP_delta_perp_Bdjpsikst0",   phaseAsymmetry(delta_perp_B, delta_perp_Bbar, bdKstarPerpendicularCenter)},
            };
            for (const auto &ap : acp_pols)
            {
                obs[ap.key] = ap.value;
                if (meas.find(ap.key) != meas.end())
                {
                    double observed    = meas.at(ap.key).getMean();
                    double uncertainty = meas.at(ap.key).getSigma();
                    double diff = ap.value - observed;
                    ll_uncorr += ForecastGaussian(ap.key, diff, uncertainty);
                }
            }
        }
    }

    return ll_uncorr;
}

//----------------------------------------------------------------------------------

double goldenmodesB_indSU3::Calculate_CorrelatedObservables(map<string, pair<TComplex, TComplex>> &amplitude_map)
{
    double ll_corr = 0.0; // Initialize the log-likelihood contribution

    string basechannel;
    bool skip_observable;
    for (const auto meas_pair : corrmeas)
    {
        skip_observable = false;
        const string &key = meas_pair.first;
        const CorrelatedGaussianObservables &corrObs = meas_pair.second;
        const vector<string> &obs_names = corrmeas_channels.at(key);

	
	// TEMPORARY DEBUG: skip correlated datasets containing angular observables
/* 	if (//key == "Bsjpsiphi_LHCb2023sim" ||
	    //key == "Bsjpsiphi_CMS2024znt" ||
	    //key == "phi_Bsjpsiphi_ATLAS2020B"   ||
	    // key == "Bdjpsikst0_LHCb2013" ||
	    // key == "Bsjpsikbst0_LHCb2025"
            //key == "Bdjpsirh_LHCb2014xpr" ||
            //key == "Bdjpsirh_LHCb2026pbn"
	    )
	  {
	    continue;
	  }
 */       

        if (obs_names.size() != corrObs.getNObs())
        {
            cerr << "Error: Mismatch in number of observables for " << key << endl;
            continue;
        }

        for (const auto &obs_name : obs_names)
        {
            // Check if the observable is already computed
            if (obs.find(obs_name) == obs.end())
            {

                // Parse the channel from the observable name
                size_t pos = obs_name.find("B");
                if (pos != string::npos)
                {
                    basechannel = obs_name.substr(pos);
                    if (find(channels.begin(), channels.end(), basechannel) == channels.end())
                    {
                        // skip if channel not in the list
                        skip_observable = true;
                        break;
                    }
                }
                else
                {
                    cerr << "Delimiter not found in " << obs_name << " so couldn't extract basechannel" << endl;
                    continue;
                }

                // Check if it's an averaged vector meson channel
                bool is_vector_channel = find(vectorMesonChannels.begin(), vectorMesonChannels.end(), basechannel) != vectorMesonChannels.end();
                string pol = GetPolarizationLabel(obs_name);
		        bool is_polarized_measurement = !pol.empty();

                pair<TComplex, TComplex> amp_pair;
                pair<TComplex, TComplex> amp0_pair;
                pair<TComplex, TComplex> ampparal_pair;
                pair<TComplex, TComplex> ampperp_pair;

                if (is_vector_channel)
                {
                    auto it0 = amplitude_map.find(basechannel + "_0");
                    auto itparal = amplitude_map.find(basechannel + "_paral");
                    auto itperp = amplitude_map.find(basechannel + "_perp");
                    if (it0 == amplitude_map.end() || itparal == amplitude_map.end() || itperp == amplitude_map.end())
                    {
                        cerr << "Warning: Polarized amplitudes not found for " << basechannel << endl;
                        continue;
                    }
                    amp0_pair = it0->second;
                    ampparal_pair = itparal->second;
                    ampperp_pair = itperp->second;
                }
                else
                {
                    auto it = amplitude_map.find(basechannel);
                    if (it == amplitude_map.end())
                    {
                        cerr << "Warning: Amplitude not found for channel " << basechannel << " in Calculate_CorrelatedObservables" << endl;
                        continue;
                    }
                    else
                    {
                        amp_pair = it->second;
                    }
                }

                // Compute the observable based on its type
                if (obs_name.rfind("C", 0) == 0)
                {
                    double c_value;
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        // Average over polarizations for C
                        double c_0 = CalculateC(amp0_pair.first, amp0_pair.second, basechannel);
                        double c_paral = CalculateC(ampparal_pair.first, ampparal_pair.second, basechannel);
                        double c_perp = CalculateC(ampperp_pair.first, ampperp_pair.second, basechannel);
                        auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                        c_value = c_0 * polfracs["f_0"] + c_paral * polfracs["f_paral"] + c_perp * polfracs["f_perp"];
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
		                string pol = GetPolarizationLabel(obs_name);
                        // Polarized measurement for vector meson channel
                        if (pol == "0")
                        {
                            c_value = CalculateC(amp0_pair.first, amp0_pair.second, basechannel);
                        }
                        else if (pol == "paral")
                        {
                            c_value = CalculateC(ampparal_pair.first, ampparal_pair.second, basechannel);
                        }
                        else if (pol == "perp")
                        {
                            c_value = CalculateC(ampperp_pair.first, ampperp_pair.second, basechannel);
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                    }
                    else
                    {
                        c_value = CalculateC(amp_pair.first, amp_pair.second, basechannel);
                    }
                    obs[obs_name] = c_value;
                }

                else if (obs_name.rfind("S", 0) == 0)
                {
                    double s_value, delta_S;
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        // Average over polarizations for S
                        auto s_0 = CalculateS(amp0_pair.first, amp0_pair.second, basechannel);
                        auto s_paral = CalculateS(ampparal_pair.first, ampparal_pair.second, basechannel);
                        auto s_perp = CalculateS(ampperp_pair.first, ampperp_pair.second, basechannel);
                        auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                        s_value = s_0.first * polfracs["f_0"] + s_paral.first * polfracs["f_paral"] + s_perp.first * polfracs["f_perp"];
                        delta_S = s_0.second * polfracs["f_0"] + s_paral.second * polfracs["f_paral"] + s_perp.second * polfracs["f_perp"];
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
                        // Polarized measurement for vector meson channel
                        if (pol == "0")
                        {
                            auto s_pair = CalculateS(amp0_pair.first, amp0_pair.second, basechannel);
                            s_value = s_pair.first;
                            delta_S = s_pair.second;
                        }
                        else if (pol == "paral")
                        {
                            auto s_pair = CalculateS(ampparal_pair.first, ampparal_pair.second, basechannel);
                            s_value = s_pair.first;
                            delta_S = s_pair.second;
                        }
                        else if (pol == "perp")
                        {
                            auto s_pair = CalculateS(ampperp_pair.first, ampperp_pair.second, basechannel);
                            s_value = s_pair.first;
                            delta_S = s_pair.second;
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                    }
                    else
                    {
                        auto s_pair = CalculateS(amp_pair.first, amp_pair.second, basechannel);
                        s_value = s_pair.first;
                        delta_S = s_pair.second;
                    }
                    obs[obs_name] = s_value;
                    obs["DeltaS_" + obs_name.substr(1)] = delta_S;
                }
                else if (obs_name.rfind("phis", 0) == 0)
                {
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        // Average over polarizations for phi_s
                        auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                        auto phi_lambda_paral = CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel);
                        auto phi_lambda_perp = CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel);
                        auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);

                        double phi_0 = get<0>(phi_lambda_0);
                        double phi_paral = get<0>(phi_lambda_paral);
                        double phi_perp = get<0>(phi_lambda_perp);

			//DEBUG
			double phi_avg = CircularMeanWeighted3( phi_0, polfracs["f_0"], phi_paral, polfracs["f_paral"],phi_perp,  polfracs["f_perp"]);
			double delta_phi_avg = CircularMeanWeighted3( get<2>(phi_lambda_0), polfracs["f_0"],get<2>(phi_lambda_paral), polfracs["f_paral"], get<2>(phi_lambda_perp),  polfracs["f_perp"]);

                        //double phi_avg = phi_0 * polfracs["f_0"] + phi_paral * polfracs["f_paral"] + phi_perp * polfracs["f_perp"];
			// double delta_phi_avg = get<2>(phi_lambda_0) * polfracs["f_0"] + get<2>(phi_lambda_paral) * polfracs["f_paral"] + get<2>(phi_lambda_perp) * polfracs["f_perp"];
                        obs[obs_name] = phi_avg;
                        obs["Delta" + obs_name] = delta_phi_avg;
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
                        // Polarized measurement for vector meson channel
                        double phi_pol, delta_phi_pol;
                        if (pol == "0")
                        {
                            auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                            phi_pol = get<0>(phi_lambda_0);
                            delta_phi_pol = get<2>(phi_lambda_0);
                        }
                        else if (pol == "paral")
                        {
                            auto phi_lambda_paral = CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel);
                            phi_pol = get<0>(phi_lambda_paral);
                            delta_phi_pol = get<2>(phi_lambda_paral);
                        }
                        else if (pol == "perp")
                        {
                            auto phi_lambda_perp = CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel);
                            phi_pol = get<0>(phi_lambda_perp);
                            delta_phi_pol = get<2>(phi_lambda_perp);
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                        obs[obs_name] = phi_pol;
                        obs["Delta" + obs_name] = delta_phi_pol;
                    }
                    else
                    {
                        // Non-vector meson channel
                        auto phi_lambda_result = CalculatePhiAndLambda(amp_pair.first, amp_pair.second, basechannel);
                        double phi = get<0>(phi_lambda_result);
                        double delta_phi = get<2>(phi_lambda_result);
                        obs[obs_name] = phi;
                        obs["Delta" + obs_name] = delta_phi;
                    }
                }
                else if (obs_name.rfind("lambda", 0) == 0)
                {
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        // Average over polarizations for |lambda|
                        auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                        auto phi_lambda_paral = CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel);
                        auto phi_lambda_perp = CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel);
                        auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);

                        double lambda_0 = get<1>(phi_lambda_0);
                        double lambda_paral = get<1>(phi_lambda_paral);
                        double lambda_perp = get<1>(phi_lambda_perp);

                        double lambda_avg = lambda_0 * polfracs["f_0"] + lambda_paral * polfracs["f_paral"] + lambda_perp * polfracs["f_perp"];
                        obs[obs_name] = lambda_avg;
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
                        // Polarized measurement for vector meson channel
                        double lambda_pol;
                        if (pol == "0")
                        {
                            auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                            lambda_pol = get<1>(phi_lambda_0);
                        }
                        else if (pol == "paral")
                        {
                            auto phi_lambda_paral = CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel);
                            lambda_pol = get<1>(phi_lambda_paral);
                        }
                        else if (pol == "perp")
                        {
                            auto phi_lambda_perp = CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel);
                            lambda_pol = get<1>(phi_lambda_perp);
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                        obs[obs_name] = lambda_pol;
                    }
                    else
                    {
                        // Non-vector meson channel
                        auto phi_lambda_result = CalculatePhiAndLambda(amp_pair.first, amp_pair.second, basechannel);
                        double lambda_val = get<1>(phi_lambda_result);
                        obs[obs_name] = lambda_val;
                    }
                }
                else if (obs_name.rfind("f_", 0) == 0 || obs_name.rfind("delta_", 0) == 0)
                {
                    // Compute polarization parameters for vector meson channels
                    auto pol_params = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                    obs["f_0_" + basechannel] = pol_params.at("f_0");
                    obs["f_paral_" + basechannel] = pol_params.at("f_paral");
                    obs["f_perp_" + basechannel] = pol_params.at("f_perp");
                    obs["delta_paral_" + basechannel] = pol_params.at("delta_paral");
                    obs["delta_perp_" + basechannel] = pol_params.at("delta_perp");
                }
                else if (obs_name.rfind("2beta", 0) == 0)
                {
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        cerr << "Error: 2beta observable not implemented for unpolarized vector meson channels: " << basechannel << endl;
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
                        // Polarized measurement for vector meson channel
                        double twobeta_pol, delta_twobeta_pol;
                        if (obs_name.find("_0") != string::npos)
                        {
                            auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                            twobeta_pol = get<0>(phi_lambda_0);
                            delta_twobeta_pol = get<2>(phi_lambda_0);
                        }
                        else if (obs_name.find("_paral") != string::npos)
                        {
                            auto phi_lambda_paral = CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel);
                            twobeta_pol = get<0>(phi_lambda_paral);
                            delta_twobeta_pol = get<2>(phi_lambda_paral);
                        }
                        else if (obs_name.find("_perp") != string::npos)
                        {
                            auto phi_lambda_perp = CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel);
                            twobeta_pol = get<0>(phi_lambda_perp);
                            delta_twobeta_pol = get<2>(phi_lambda_perp);
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                        obs[obs_name] = twobeta_pol;
                        obs["Delta" + obs_name] = delta_twobeta_pol;
                    }
                    else
                    {
                        // Non-vector meson channel
                        auto phi_lambda_result = CalculatePhiAndLambda(amp_pair.first, amp_pair.second, basechannel);
                        double phi_s = get<0>(phi_lambda_result);
                        double delta_phi_s = get<2>(phi_lambda_result);

                        obs[obs_name] = phi_s;
                        obs["Delta" + obs_name] = delta_phi_s;
                    }
                }
                else if (obs_name.rfind("delta2beta", 0) == 0)
                {
                    if (is_vector_channel && is_polarized_measurement)
                    {
                        double delta_twobeta_pol, delta_delta_twobeta_pol;
                        if (obs_name.find("_paral") != string::npos)
                        {
                            auto phi_lambda_paral = CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel);
                            auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                            delta_twobeta_pol = AngleDiff(get<0>(phi_lambda_paral), get<0>(phi_lambda_0));
                            delta_delta_twobeta_pol = AngleDiff(get<2>(phi_lambda_paral), get<2>(phi_lambda_0));
                        }
                        else if (obs_name.find("_perp") != string::npos)
                        {
                            auto phi_lambda_perp = CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel);
                            auto phi_lambda_0 = CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel);
                            delta_twobeta_pol = AngleDiff(get<0>(phi_lambda_perp), get<0>(phi_lambda_0));
                            delta_delta_twobeta_pol = AngleDiff(get<2>(phi_lambda_perp), get<2>(phi_lambda_0));
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                        obs[obs_name] = delta_twobeta_pol;
                        obs["Delta" + obs_name] = delta_delta_twobeta_pol;
                    }
                    else
                    {
                        cerr << "Error: delta2beta observable only implemented for polarized vector meson channels: " << basechannel << endl;
                    }
                }
                else if (obs_name.rfind("alpha_", 0) == 0)
                {
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        cerr << "Error: alpha observable not implemented for unpolarized vector meson channels: " << basechannel << endl;
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
                        // Polarized measurement for vector meson channel
                        double alpha_pol;
                        if (pol == "0")
                        {
                            double lambda = get<1>(CalculatePhiAndLambda(amp0_pair.first, amp0_pair.second, basechannel));
                            alpha_pol = (1. - lambda) / (1. + lambda);
                        }
                        else if (pol == "paral")
                        {
                            double lambda = get<1>(CalculatePhiAndLambda(ampparal_pair.first, ampparal_pair.second, basechannel));
                            alpha_pol = (1. - lambda) / (1. + lambda);
                        }
                        else if (pol == "perp")
                        {
                            double lambda = get<1>(CalculatePhiAndLambda(ampperp_pair.first, ampperp_pair.second, basechannel));
                            alpha_pol = (1. - lambda) / (1. + lambda);
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                        obs[obs_name] = alpha_pol;
                    }
                    else
                    {
                        cerr << "Error: alpha observable not implemented for non-vector meson channels: " << basechannel << endl;
                    }
                }
                else if (obs_name.rfind("ACP", 0) == 0)
                {
                    double acp_value;
                    if (is_vector_channel && !is_polarized_measurement)
                    {
                        // Average over polarizations for ACP
                        double acp_0 = CalculateAcp(amp0_pair.first, amp0_pair.second);
                        double acp_paral = CalculateAcp(ampparal_pair.first, ampparal_pair.second);
                        double acp_perp = CalculateAcp(ampperp_pair.first, ampperp_pair.second);
                        auto polfracs = CalculatePolarizations(amp0_pair, ampparal_pair, ampperp_pair);
                        acp_value = acp_0 * polfracs["f_0"] + acp_paral * polfracs["f_paral"] + acp_perp * polfracs["f_perp"];
                    }
                    else if (is_vector_channel && is_polarized_measurement)
                    {
                        // Polarized measurement for vector meson channel
                        if (pol == "0")
                        {
                            acp_value = CalculateAcp(amp0_pair.first, amp0_pair.second);
                        }
                        else if (pol == "paral")
                        {
                            acp_value = CalculateAcp(ampparal_pair.first, ampparal_pair.second);
                        }
                        else if (pol == "perp")
                        {
                            acp_value = CalculateAcp(ampperp_pair.first, ampperp_pair.second);
                        }
                        else
                        {
                            cerr << "Error: Unknown polarization in " << obs_name << endl;
                            continue;
                        }
                    }
                    else
                    {
                        acp_value = CalculateAcp(amp_pair.first, amp_pair.second);
                    }
                    obs[obs_name] = acp_value;
                }
                else
                {
                    cerr << "Error: Unknown observable " << obs_name << endl;
                    continue;
                }
            }
        }

        if (skip_observable)
        {
            continue; // Skip this correlated observable if any channel was missing
        }
        TVectorD res(corrObs.getNObs());
        for (size_t i = 0; i < corrObs.getNObs(); ++i)
        {
            const string &obs_name = obs_names[i];
            if ((forecastAudit || futureEnabled) && obs.find(obs_name) == obs.end())
                throw std::runtime_error("Missing correlated prediction: " + obs_name);
            res(i) = obs[obs_name];
        }
        if (forecastAudit || futureEnabled) {
            ++forecastCounts["corr:" + key];
            for (size_t i = 0; i < obs_names.size(); ++i)
                RecordForecastPrediction(obs_names[i], res(i), corrObs.isAngle(i));
        }
        ll_corr += CorrelatedWeight(key, corrObs, res, obs_names);
    }

    return ll_corr;
}

//------------------------------------------------------------



double goldenmodesB_indSU3::LogLikelihood(const vector<double> &parameters)
{

    obs.clear();     // Clear obs map for each iteration
    if (forecastAudit || futureEnabled) { forecastPredictions.clear(); forecastAngles.clear(); forecastCounts.clear(); }
    double ll = 0.0; // Log-likelihood accumulator

    if (parameters.empty())
    {
        cerr << "Error: Empty parameters vector!" << endl;
        return log(0.);
    }

    // Populate parameterValues from BAT parameters (by name, robust against parameter ordering)
    for (unsigned int i = 0; i < GetNParameters(); ++i)
    {
        const string &paramName = GetParameter(i).GetName();
        SetParameterValue(paramName, parameters[i]);
        obs[paramName] = parameters[i];
    }

    // Extract CKM parameters by name and compute CKM elements
    ckm.computeCKM(
        getParameterValue("CKM_Vud"),
        getParameterValue("CKM_Vcb"),
        getParameterValue("CKM_Vub"),
        getParameterValue("CKM_gamma"),
        true);

    obs["2beta"] = ckm.get_beta() * 2.0;
    obs["phis"] = ckm.get_betas() * -2.0;

    // eta-eta' mixing angle
    double theta_P = getParameterValue("theta_P");

    lam_bs_c = ckm.getVcs() * TComplex::Conjugate(ckm.getVcb());
    lam_bs_u = ckm.getVus() * TComplex::Conjugate(ckm.getVub());
    lam_bd_c = ckm.getVcd() * TComplex::Conjugate(ckm.getVcb());
    lam_bd_u = ckm.getVud() * TComplex::Conjugate(ckm.getVub());
    lamst_bs_c = ckm.getVcb() * TComplex::Conjugate(ckm.getVcs());
    lamst_bs_u = ckm.getVub() * TComplex::Conjugate(ckm.getVus());
    lamst_bd_c = ckm.getVcb() * TComplex::Conjugate(ckm.getVcd());
    lamst_bd_u = ckm.getVub() * TComplex::Conjugate(ckm.getVud());

    // Fill obs histograms for amplitude modulus and phase (canonicalised: abs >= 0, arg in (-pi, pi])
    for (const auto &channel : channelNamesSU3)
    {
        for (const auto &param : channelParameters[channel])
        {
            if (param.size() >= 4 && param.substr(param.size() - 4) == "_abs")
            {
                string baseName = param.substr(0, param.size() - 4);
                obs[baseName + "_abs"] = getPar(baseName).Rho();
                obs[baseName + "_arg"] = getPar(baseName).Theta();
            }
        }
    }

    // Build the amplitude map using physical amplitudes

    amplitude_map.clear();
    amplitude_parts.clear();

    for (const string &channel : channelNamesSU3)
    {
        compute_decay_amplitudes(channel);

        // For CP observables, add K0s and K0l cases with the same amplitudes as Bdjpsik0
        if (channel == "Bdjpsik0")
        {
            amplitude_map["Bdjpsik0s"] = make_pair(amplitude_map.at("Bdjpsik0").first / sqrt(2.), amplitude_map.at("Bdjpsik0").second / sqrt(2.)); 
            amplitude_map["Bdjpsik0l"] = make_pair(amplitude_map.at("Bdjpsik0").first / sqrt(2.), amplitude_map.at("Bdjpsik0").second / sqrt(2.));
            // the K_S / K_L states are overall rescalings of Bdjpsik0, so the
            // leading / subleading split carries over with the same factor
            scaleAmplitudeParts("Bdjpsik0", "Bdjpsik0s", 1. / sqrt(2.));
            scaleAmplitudeParts("Bdjpsik0", "Bdjpsik0l", 1. / sqrt(2.));
            //    cout << "Mapped Bdjpsik0 to Bdjpsik0s and Bdjpsik0l" << endl;
        }
        else if (channel == "Bsjpsik0b")
        {
            // Also map Bsjpsik0b -> Bsjpsik0s for observables
            amplitude_map["Bsjpsik0s"] = make_pair(amplitude_map.at("Bsjpsik0b").first / sqrt(2.), amplitude_map.at("Bsjpsik0b").second / sqrt(2.));
            amplitude_map["Bsjpsik0l"] = make_pair(-amplitude_map.at("Bsjpsik0b").first / sqrt(2.), -amplitude_map.at("Bsjpsik0b").second / sqrt(2.));
            scaleAmplitudeParts("Bsjpsik0b", "Bsjpsik0s",  1. / sqrt(2.));
            scaleAmplitudeParts("Bsjpsik0b", "Bsjpsik0l", -1. / sqrt(2.));
            //    cout << "Mapped Bsjpsik0b to Bsjpsik0s" << endl;
        }
    }

    for (const string &channel : channels)
    {
        // compute amplitudes for eta and etaprime final states
        if ((channel.length() >= strlen("eta") && channel.compare(channel.length() - strlen("eta"), strlen("eta"), "eta") == 0))
        {
            amplitude_map[channel] = make_pair(cos(theta_P) * amplitude_map.at(channel + "8").first - sin(theta_P) * amplitude_map.at(channel + "1").first,
                                               cos(theta_P) * amplitude_map.at(channel + "8").second - sin(theta_P) * amplitude_map.at(channel + "1").second);
            amplitude_map[channel + "p"] = make_pair(sin(theta_P) * amplitude_map.at(channel + "8").first + cos(theta_P) * amplitude_map.at(channel + "1").first,
                                                     sin(theta_P) * amplitude_map.at(channel + "8").second + cos(theta_P) * amplitude_map.at(channel + "1").second);
            // eta and eta' are the same linear combinations of the eta_8 and
            // eta_1 amplitudes, so their brackets mix in exactly the same way
            combineAmplitudeParts(channel,       channel + "8",  cos(theta_P),
                                                 channel + "1", -sin(theta_P));
            combineAmplitudeParts(channel + "p", channel + "8",  sin(theta_P),
                                                 channel + "1",  cos(theta_P));
        }
    }

    // Check NaN/Inf values in amplitudes
    for (const auto &[chan, amp_pair] : amplitude_map)
    {
        if (isnan(amp_pair.first.Rho()) || isinf(amp_pair.first.Rho()) ||
            isnan(amp_pair.second.Rho()) || isinf(amp_pair.second.Rho()))
        {
            cerr << "Invalid amplitude (NaN or Inf) for channel: " << chan << endl;
            return log(0.);
        }
    }

    // Calculate BRs, polarization fractions, CP asymmetries, etc., and fill obs map
    for (const string &channel : channels)
    {
        auto ch = parseChannel(channel);

        bool is_vector_channel = find(vectorMesonChannels.begin(), vectorMesonChannels.end(), channel) != vectorMesonChannels.end();

        // Branching Ratio
        double br = CalculateBR(amplitude_map[channel].first, amplitude_map[channel].second, channel);
        obs["BR_" + channel] = br;
        // Keep the rate (including the pi0 upper limit), but no 0/0 observables.
        if (hasZeroSignal(channel)) continue;
        // Polarization fractions and phases for vector meson channels
        if (is_vector_channel)
        {
            auto pol_params = CalculatePolarizations(amplitude_map[channel + "_0"], amplitude_map[channel + "_paral"], amplitude_map[channel + "_perp"]);
            obs["f_0_" + channel] = pol_params.at("f_0");
            obs["f_paral_" + channel] = pol_params.at("f_paral");
            obs["f_perp_" + channel] = pol_params.at("f_perp");
            obs["delta_paral_" + channel] = pol_params.at("delta_paral");
            obs["delta_perp_" + channel] = pol_params.at("delta_perp");
        }
        // Direct CP Asymmetry for charged B decays
        if (ch.first == "Bp")
        {
            if (is_vector_channel)
            {
                // Average over polarizations for ACP in vector meson channels
                double acp_0 = CalculateAcp(amplitude_map[channel + "_0"].first, amplitude_map[channel + "_0"].second);
                obs["ACP_" + channel + "_0"] = acp_0;
                double acp_paral = CalculateAcp(amplitude_map[channel + "_paral"].first, amplitude_map[channel + "_paral"].second);
                obs["ACP_" + channel + "_paral"] = acp_paral;
                double acp_perp = CalculateAcp(amplitude_map[channel + "_perp"].first, amplitude_map[channel + "_perp"].second);
                obs["ACP_" + channel + "_perp"] = acp_perp;
                double acp_avg = acp_0 * obs["f_0_" + channel] + acp_paral * obs["f_paral_" + channel] + acp_perp * obs["f_perp_" + channel];
                obs["ACP_" + channel] = acp_avg;
            }
            else
            {
                double acp = CalculateAcp(amplitude_map[channel].first, amplitude_map[channel].second);
                obs["ACP_" + channel] = acp;
            }
        }
        // S and C parameters for neutral B decays
        if (ch.first == "Bd" || ch.first == "Bs")
        {
            if (is_vector_channel)
            {
                // Average over polarizations for S and C in vector meson channels
                double c_0 = CalculateC(amplitude_map[channel + "_0"].first, amplitude_map[channel + "_0"].second, channel);
                auto s_0 = CalculateS(amplitude_map[channel + "_0"].first, amplitude_map[channel + "_0"].second, channel);
                double c_paral = CalculateC(amplitude_map[channel + "_paral"].first, amplitude_map[channel + "_paral"].second, channel);
                auto s_paral = CalculateS(amplitude_map[channel + "_paral"].first, amplitude_map[channel + "_paral"].second, channel);
                double c_perp = CalculateC(amplitude_map[channel + "_perp"].first, amplitude_map[channel + "_perp"].second, channel);
                auto s_perp = CalculateS(amplitude_map[channel + "_perp"].first, amplitude_map[channel + "_perp"].second, channel);

                double c_avg = c_0 * obs["f_0_" + channel] + c_paral * obs["f_paral_" + channel] + c_perp * obs["f_perp_" + channel];
                double s_avg = s_0.first * obs["f_0_" + channel] + s_paral.first * obs["f_paral_" + channel] + s_perp.first * obs["f_perp_" + channel];
                double delta_S_avg = s_0.second * obs["f_0_" + channel] + s_paral.second * obs["f_paral_" + channel] + s_perp.second * obs["f_perp_" + channel];

                obs["C_" + channel] = c_avg;
                obs["S_" + channel] = s_avg;
                obs["DeltaS_" + channel] = delta_S_avg;
            }
            else
            {
                double c_param = CalculateC(amplitude_map[channel].first, amplitude_map[channel].second, channel);
                auto s_pair = CalculateS(amplitude_map[channel].first, amplitude_map[channel].second, channel);
                obs["C_" + channel] = c_param;
                obs["S_" + channel] = s_pair.first;
                obs["DeltaS_" + channel] = s_pair.second;
            }

            // auto phi_lambda = CalculatePhiAndLambda(amplitude_map[channel].first, amplitude_map[channel].second, channel);
            // obs["phi_" + channel] = get<0>(phi_lambda);
            // obs["lambda_" + channel] = get<1>(phi_lambda);
            // obs["Deltaphi_" + channel] = get<2>(phi_lambda);
        }
    }

    // Forecast-only transversity CP coordinates for Bs -> J/psi phi.
    // Use the existing CP-eigenvalue-stripped phase convention, not asin(S).
    // No contribution to the current experimental likelihood is added.
    if ((forecastAudit || futureEnabled) && flagBJPSIV) {
        const string ch = "Bsjpsiphi";
        const auto evaluate = [&](const string& pol) {
            const auto& a = amplitude_map.at(ch + "_" + pol);
            return CalculatePhiAndLambda(a.first, a.second, ch);
        };
        const auto longitudinal = evaluate("0");
        const auto parallel = evaluate("paral");
        const auto perpendicular = evaluate("perp");
        for (const auto& pol : vector<string>{"0", "paral", "perp"}) {
            const auto& v = pol == "0" ? longitudinal : (pol == "paral" ? parallel : perpendicular);
            obs["phis_" + pol + "_" + ch] = get<0>(v);
            obs["lambda_" + pol + "_" + ch] = get<1>(v);
            obs["Deltaphis_" + pol + "_" + ch] = get<2>(v);
        }
        const double l0 = get<1>(longitudinal);
        obs["phis_diff_paral_" + ch] = WrapAngle(get<0>(parallel) - get<0>(longitudinal));
        obs["phis_diff_perp_" + ch] = WrapAngle(get<0>(perpendicular) - get<0>(longitudinal));
        obs["lambda_ratio_paral_" + ch] = l0 > 0. ? get<1>(parallel) / l0 : std::numeric_limits<double>::quiet_NaN();
        obs["lambda_ratio_perp_" + ch] = l0 > 0. ? get<1>(perpendicular) / l0 : std::numeric_limits<double>::quiet_NaN();
    }

    // Add contributions from uncorrelated and correlated observables
    const double oldUncorrelated = Calculate_UncorrelatedObservables(amplitude_map);
    const double oldCorrelated = Calculate_CorrelatedObservables(amplitude_map);
    if (futureEnabled) {
        lastExperimentalLL = EvaluateFutureExperimental();
        ll += lastExperimentalLL;
    } else {
        lastExperimentalLL = oldUncorrelated + oldCorrelated;
        ll += oldUncorrelated;
        ll += oldCorrelated;
    }


    // SU(3) breaking penalty
    double local_su3_sigma = su3_sigma;
    if (su3_sigma_is_free) {
        local_su3_sigma = getParameterValue("su3_sigma");
    }
    const double su3Penalty = CalculateSU3Penalty(local_su3_sigma);
    ll += su3Penalty;
    likelihoodWeights.Record("SU3Breaking", su3Penalty, "constraint");

    return ll;
}

//---------------------------------------------------------



//---------------------------------------------------------

double goldenmodesB_indSU3::CalculateSU3Penalty(double sigma) const
{
    if (sigma <= 0.) return 0.;
    double penalty = 0.;
    for (const auto &p : su3Pairs) {
        try {
            if (su3_weight == "abs") {
                // Penalise |A1| - |A2| using the stored _abs parameters directly; arg is never read.
                double a1 = std::abs(getParameterValue(p.first + "_abs"));
                double a2 = std::abs(getParameterValue(p.second + "_abs"));
                double avg = 0.5 * (a1 + a2);
                if (avg > 1e-10) {
                    double diff = a1 - a2;
                    penalty -= 0.5 * diff * diff / (avg * avg * sigma * sigma);
                }
                continue;
            }

            // "complex" and "reim" modes need the full amplitude, with re/im derived from abs/arg
            TComplex A1 = getPar(p.first);
            TComplex A2 = getPar(p.second);
            if (su3_weight == "complex") {
                // Default: penalise |A1 - A2| normalised by average modulus
                double avg = 0.5 * (A1.Rho() + A2.Rho());
                if (avg > 1e-10) {
                    TComplex diff = A1 - A2;
                    penalty -= 0.5 * diff.Rho2() / (avg * avg * sigma * sigma);
                }
            } else if (su3_weight == "reim") {
                // Alternative: penalise Re and Im parts separately
                double dRe   = A1.Re() - A2.Re();
                double dIm   = A1.Im() - A2.Im();
                double avgRe = 0.5 * (std::abs(A1.Re()) + std::abs(A2.Re()));
                double avgIm = 0.5 * (std::abs(A1.Im()) + std::abs(A2.Im()));
                if (avgRe > 1e-10)
                    penalty -= 0.5 * dRe * dRe / (avgRe * avgRe * sigma * sigma);
                if (avgIm > 1e-10)
                    penalty -= 0.5 * dIm * dIm / (avgIm * avgIm * sigma * sigma);
            }
            else {
                cerr << "Error: Unknown su3_weight option: " << su3_weight << endl;
                exit(1);
            }
        } catch (...) {
            // parameter not active (channel not included), skip
        }
    }
    return penalty;
}

//---------------------------------------------------------

double goldenmodesB_indSU3::CalculateEWPPenalty() const
{
    if (ewp_limit <= 0.) return 0.;
    double penalty = 0.;
    for (const auto &name : ewpParamBaseNames) {
        try {
            TComplex A = getPar(name);
            penalty -= 0.5 * A.Rho2() / (ewp_limit * ewp_limit);
        } catch (...) {
            // parameter not active, skip
        }
    }
    return penalty;
}

void goldenmodesB_indSU3::MCMCUserIterationInterface()
{
    int mpi_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    if (mpi_rank != 0) return; // only rank 0 fills histograms

    vector<double> pars;

    for (unsigned int i = 0; i < GetNColdChains(); ++i)
    {
        pars = fMCMCStates.at(i).parameters;
        try
        {
            obs["LogLikelihood"] = EvaluateOutputLikelihood(pars);
        }
        catch (const exception &e)
        {
            if (GetWriteMCMCWeights()) throw;
            cerr << "Error in LogLikelihood: " << e.what() << endl;
            return;
        }
        WriteLikelihoodWeights(i, obs.at("LogLikelihood"));

        obs["sin_myphid"] = sin(obs.at("myphid"));

        // |subleading / leading| hadronic ratio for every channel (and every
        // transversity in the V sector).  Both brackets were filled by the
        // call to LogLikelihood above, i.e. at this same MCMC state.
        for (const auto &key : ratioKeys()) {
            double ratio = 0.0;
            auto it_parts = amplitude_parts.find(key);
            if (it_parts != amplitude_parts.end()) {
                const double norm = it_parts->second.first.Rho();
                // The exact zero-denominator case can occur at the initial
                // MCMC midpoint; avoid an undefined ratio in the histogram.
                if (norm > 1.e-12)
                    ratio = it_parts->second.second.Rho() / norm;
            }
            obs["FullPenguinRatio_" + key] = ratio;
        }

        // Compute SU3-breaking ratios and store in obs so fillh1d() picks them up
        for (const auto &p : su3Pairs) {
            const string hname = "SU3ratio_" + p.first + "_vs_" + p.second;
            try {
                TComplex A1 = getPar(p.first);
                TComplex A2 = getPar(p.second);
                double avg = 0.5 * (A1.Rho() + A2.Rho());
                if (su3_weight == "abs") {
                    obs[hname] = (avg > 1e-10) ? std::abs(A1.Rho() - A2.Rho()) / avg : 0.;
                }
                else if (su3_weight == "complex") {
                    obs[hname] = (avg > 1e-10) ? TComplex(A1 - A2).Rho() / avg : 0.;
                }
                else if (su3_weight == "reim") {
                    double dRe   = A1.Re() - A2.Re();
                    double dIm   = A1.Im() - A2.Im();
                    double avgRe = 0.5 * (std::abs(A1.Re()) + std::abs(A2.Re()));
                    double avgIm = 0.5 * (std::abs(A1.Im()) + std::abs(A2.Im()));
                    double ratioRe = (avgRe > 1e-10) ? std::abs(dRe) / avgRe : 0.;
                    double ratioIm = (avgIm > 1e-10) ? std::abs(dIm) / avgIm : 0.;
                    obs[hname] = std::max(ratioRe, ratioIm);
                }
                else {
                    cerr << "Error: Unknown su3_weight option: " << su3_weight << endl;
                    exit(1);
                }
            } catch (...) {
                obs[hname] = 0.;
            }
        }

        // Directly fill histograms
        histos.fillh1d();
    }
}

void goldenmodesB_indSU3::SaveHistograms(const string &filename)
{
    TFile file(filename.c_str(), "RECREATE");

    // Write all histograms to the file
    for (const auto &histPair : histos.h1d)
    {
        histPair.second->Write();
    }

    // Write all 2D histograms
    for (const auto &histPair : histos.h2d)
    {
        histPair.second->Write();
    }

    file.Close();
    cout << "Histograms saved to " << filename << endl;
}

// ---------------------------------------------------------

// void goldenmodesB_indSU3::PrintObservablePulls(const string &filename)
// {
//     ofstream outfile(filename);

//     if (!outfile.is_open())
//     {
//         cerr << "Error: Unable to open file " << filename << endl;
//         return;
//     }

//     // Header for the output file
//     outfile << "Observable\t\t Measurement\t\t Mean\t\t Sigma\t\t Pull\n";

//     // Define mappings for observable names and measurement keys
//     map<string, string> measMap = {
//         {"BR_Bdjpsik0", "BRBdjpsik0"}, {"BR_Bdjpsip0", "BRBdjpsip0"}, {"BR_Bdjpsiom", "BRBdjpsiom"}, {"BR_Bpjpsikp", "BRBpjpsikp"}, {"BR_Bpjpsipp", "BRBpjpsipp"}, {"BR_Bsjpsiph", "BRBsjpsiph"}, {"BR_Bsjpsik0s", "BRBsjpsik0s"}, {"BR_Bdjpsirh", "BRBdjpsirh"}, {"BR_Bdjpsikst", "BRBdjpsikst"}, {"BR_Bsjpsikst", "BRBsjpsikst"}, {"C_Bdjpsik0s", "CBdjpsik0s"}, {"C_Bdjpsik0l", "CBdjpsik0l"}, {"S_Bdjpsik0s", "SBdjpsik0s"}, {"S_Bdjpsik0l", "SBdjpsik0l"}, {"C_Bdjpsip0", "CBdjpsip0"}, {"S_Bdjpsip0", "SBdjpsip0"}, {"ACP_Bpjpsikp", "ACPBpjpsikp"}, {"ACP_Bpjpsipp", "ACPBpjpsipp"}, {"deltaA_Bpjpsipp_Bpjpsikp", "deltaA_Bpjpsipp_Bpjpsikp"}, {"R_Bpjpsipp_Bpjpsikp", "R_Bpjpsipp_Bpjpsikp"}, {"lambda_Bsjpsiph", "lambda_Bsjpsiph"}, {"phi_Bsjpsiph", "phi_Bsjpsiph"}, {"f_perp_Bsjpsiph", "f_perp_Bsjpsiph"}, {"f_paral_Bsjpsiph", "f_paral_Bsjpsiph"}, {"f_0_Bsjpsiph", "f_0_Bsjpsiph"}, {"delta_perp_Bsjpsiph", "delta_perp_Bsjpsiph"}, {"delta_paral_Bsjpsiph", "delta_paral_Bsjpsiph"}, {"R_Bdjpsiom_Bdjpsirh", "R_Bdjpsiom_Bdjpsirh"}, {"R_Bdjpsikst_Bdjpsik0", "R_Bdjpsikst_Bdjpsik0"}, {"C_Bdjpsikst", "CBdjpsikst"}, {"S_Bdjpsikst", "SBdjpsikst"}, {"f_0_Bdjpsikst", "f_0_Bdjpsikst"}, {"f_paral_Bdjpsikst", "f_paral_Bdjpsikst"}, {"f_perp_Bdjpsikst", "f_perp_Bdjpsikst"}, {"delta_paral_Bdjpsikst", "delta_paral_Bdjpsikst"}, {"delta_perp_Bdjpsikst", "delta_perp_Bdjpsikst"}, {"f_0_Bsjpsikst", "f_0_Bsjpsikst"}, {"f_paral_Bsjpsikst", "f_paral_Bsjpsikst"}, {"delta_paral_Bsjpsikst", "delta_paral_Bsjpsikst"}, {"delta_perp_Bsjpsikst", "delta_perp_Bsjpsikst"}, {"A0_CP_Bsjpsikst", "A0_CP_Bsjpsikst"}, {"Aparal_CP_Bsjpsikst", "Aparal_CP_Bsjpsikst"}, {"Aperp_CP_Bsjpsikst", "Aperp_CP_Bsjpsikst"}, {"BR_Bddpdm", "BRBddpdm"}, {"C_Bddpdm", "CBddpdm"}, {"S_Bddpdm", "SBddpdm"}, {"BR_Bsdspdsm", "BRBsdspdsm"}, {"C_Bsdspdsm", "CBsdspdsm"}, {"S_Bsdspdsm", "SBsdspdsm"}, {"BR_Bpdpd0b", "BRBpdpd0b"}, {"ACP_Bpdpd0b", "ACPBpdpd0b"}, {"BR_Bpdspd0b", "BRBpdspd0b"}, {"ACP_Bpdspd0b", "ACPBpdspd0b"}

//     };

//     for (const auto &histPair : histos.h1d)
//     {
//         const string &obs_name = histPair.first;
//         TH1D *hist = histPair.second;

//         double obs_mean = hist->GetMean();
//         double obs_measurement = 0.0;
//         double sigma_measurement = 0.0;
//         bool found_measurement = false;

//         // Check if the observable exists in `newmeas` first
//         if (measMap.find(obs_name) != measMap.end())
//         {
//             const string &key = measMap[obs_name];

//             if (newmeas.find(key) != newmeas.end())
//             {
//                 obs_measurement = newmeas.at(key).getMean();
//                 sigma_measurement = newmeas.at(key).getSigma();
//                 found_measurement = true;
//             }
//             else if (meas.find(key) != meas.end())
//             {
//                 // Use `meas` only if it is not found in `newmeas`
//                 obs_measurement = meas.at(key).getMean();
//                 sigma_measurement = meas.at(key).getSigma();
//                 found_measurement = true;
//             }
//         }

//         if (found_measurement)
//         {
//             // Calculate the pull value: (predicted - observed) / uncertainty
//             double pull = (obs_mean - obs_measurement) / sigma_measurement;

//             outfile << obs_name << "\t"
//                     << obs_measurement << "\t"
//                     << obs_mean << "\t"
//                     << sigma_measurement << "\t"
//                     << pull << "\n";
//         }
//     }

//     outfile.close();
//     cout << "Pull values saved to " << filename << endl;
// }

// Pure parameter classifiers: no likelihood evaluation or observable mutation.
#include "diagnostics/GoldenModesPTRegions.h"
std::vector<BCEngineMCMC::PTDiagnosticPartition> goldenmodesB_indSU3::DefinePTDiagnosticPartitions() const
{
    return GoldenModesPT::definitions(*this, ptRegionIndices);
}
void goldenmodesB_indSU3::ClassifyPTDiagnosticRegions(const std::vector<double>& parameters,
                                                    std::vector<unsigned>& labels) const
{
    GoldenModesPT::classify(ptRegionIndices, parameters, labels);
}

// Read-only forecast audit: do not change the current likelihood.
void goldenmodesB_indSU3::RecordForecastPrediction(const string& name, double prediction, bool angle)
{
    if (!std::isfinite(prediction)) throw std::runtime_error("Nonfinite prediction: " + name);
    auto flag = forecastAngles.emplace(name, angle);
    if (!flag.second && flag.first->second != angle)
        throw std::runtime_error("Conflicting angle flags: " + name);
    auto inserted = forecastPredictions.emplace(name, prediction);
    if (!inserted.second) {
        double diff = prediction - inserted.first->second;
        if (angle)
            diff = std::remainder(diff, 2.*M_PI);
        double scale = std::max({1.e-12, std::abs(prediction), std::abs(inserted.first->second)});
        if (std::abs(diff) > 1.e-9*scale + 1.e-14)
            throw std::runtime_error("Same observable has inconsistent predictions: " + name);
    }
}

double goldenmodesB_indSU3::ForecastGaussian(const string& name, double residual, double sigma, bool angle)
{
    if (forecastAudit || futureEnabled) {
        auto d = meas.at(name);
        ++forecastCounts["uncorr:" + name];
        RecordForecastPrediction(name, d.getMean() + residual, angle);
    }
    return likelihoodWeights.Gaussian(name, residual, sigma);
}

void goldenmodesB_indSU3::ExportForecastAudit(const string& prefix) const
{
    if (!forecastAudit || forecastCounts.empty()) throw std::runtime_error("Evaluate a sample with audit enabled first");
    std::ofstream m(prefix+"_measurements.tsv"), p(prefix+"_precision.tsv"), u(prefix+"_unused.tsv");
    if (!m || !p || !u) throw std::runtime_error("Cannot open audit output");
    m << std::setprecision(17) << "block\tobservable\tcentral\tmultiplicity\tangle\n";
    p << std::setprecision(17) << "block\trow\tcol\tprecision\n";
    u << "block\treason\n";
    for (const auto& kv : meas) {
        auto block = "uncorr:"+kv.first;
        auto cnt = forecastCounts.find(block);
        if (cnt==forecastCounts.end()) { u << block << "\tnot evaluated\n"; continue; }
        auto d=kv.second;
        const double sig=d.getSigma();
        if (!(sig>0.) || !std::isfinite(sig)) throw std::runtime_error("Invalid sigma: "+kv.first);
        m << block << '\t' << kv.first << '\t' << d.getMean() << '\t' << cnt->second << '\t' << forecastAngles.at(kv.first) << '\n';
        p << block << '\t' << kv.first << '\t' << kv.first << '\t' << 1./(sig*sig) << '\n';
    }
    for (const auto& kv : corrmeas) {
        auto block="corr:"+kv.first;
        auto cnt=forecastCounts.find(block);
        if (cnt==forecastCounts.end()) { u << block << "\tnot evaluated\n"; continue; }
        const auto& names=corrmeas_channels.at(kv.first);
        const auto& means=kv.second.getObs();
        const auto& precision=kv.second.getCov(); // inverse covariance!
        for (size_t i=0;i<names.size();++i) {
            m << block << '\t' << names[i] << '\t' << means(i) << '\t' << cnt->second << '\t' << kv.second.isAngle(i) << '\n';
            for (size_t j=0;j<names.size();++j)
                p << block << '\t' << names[i] << '\t' << names[j] << '\t' << precision(i,j) << '\n';
        }
    }
}

// Future dataset: standardized residuals and inverse correlation matrix.
// The old evaluators populate predictions, but their log weights are not added.
void goldenmodesB_indSU3::LoadFutureLikelihood(const string& path)
{
    std::ifstream f(path);
    size_t n=0;
    if (!(f>>n) || n==0 || n>1000) throw std::runtime_error("Invalid future dataset: "+path);
    vector<FutureCoordinate> coords;
    std::unordered_set<string> keys;
    for (size_t i=0;i<n;++i) {
        FutureCoordinate c; int angle=-1;
        if (!(f>>c.key>>c.center>>c.sigma>>angle) || !std::isfinite(c.center) ||
            !std::isfinite(c.sigma) || c.sigma<=0 || (angle!=0 && angle!=1) ||
            (c.key.rfind("obs__",0)!=0 && c.key.rfind("pred__",0)!=0) || !keys.insert(c.key).second)
            throw std::runtime_error("Invalid future coordinate: "+c.key);
        c.angle=angle; coords.push_back(c);
    }
    TMatrixDSym P(n); vector<FuturePrecisionTerm> terms;
    for (size_t i=0;i<n;++i) for (size_t j=0;j<n;++j) {
        double x;
        if (!(f>>x) || !std::isfinite(x)) throw std::runtime_error("Invalid future precision");
        P(i,j)=x; if (x!=0.) terms.push_back({i,j,x});
    }
    string extra; if(f>>extra) throw std::runtime_error("Unexpected trailing future data");
    for (size_t i=0;i<n;++i) for(size_t j=0;j<i;++j)
        if (std::abs(P(i,j)-P(j,i))>1.e-10*std::max({1.,std::abs(P(i,j)),std::abs(P(j,i))}))
            throw std::runtime_error("Future precision not symmetric");
    TDecompChol chol(P); if(!chol.Decompose()) throw std::runtime_error("Future precision not positive definite");
    futureCoordinates=std::move(coords); futurePrecision=std::move(terms); futureEnabled=true;
}

double goldenmodesB_indSU3::EvaluateFutureExperimental() const
{
    vector<double> z; z.reserve(futureCoordinates.size());
    for (const auto& c:futureCoordinates) {
        const bool pred=c.key.rfind("pred__",0)==0;
        const auto& m=pred?forecastPredictions:obs;
        const string name=c.key.substr(pred?6:5);
        auto it=m.find(name);
        if(it==m.end() || !std::isfinite(it->second)) throw std::runtime_error("Missing future prediction: "+c.key);
        if (pred && forecastAngles.at(name) != c.angle)
            throw std::runtime_error("Future angle flag disagrees with audited measurement: " + c.key);
        double d=it->second-c.center;
        if(c.angle) d=std::remainder(d,2.*M_PI);
        z.push_back(d/c.sigma);
    }
    double chi2=0.; for(const auto& term:futurePrecision) chi2+=term.value*z[term.i]*z[term.j];
    if (!std::isfinite(chi2)) throw std::runtime_error("Nonfinite future chi2");
    return -.5*chi2;
}
