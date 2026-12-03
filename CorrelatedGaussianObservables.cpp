#include "CorrelatedGaussianObservables.h"
#include <TMatrixDSymEigen.h>
#include <unistd.h>  // for sleep()
#include <cmath>
#include <stdexcept>

CorrelatedGaussianObservables::CorrelatedGaussianObservables(vector<dato> v_i,
        const TMatrixDSym& corr_i)
  {

    Int_t n = v_i.size(), i=0;
    Obs.ResizeTo(n);
    setAngles(v_i);
    TVectorD Sig(n);

    for(vector<dato>::iterator it = v_i.begin(); it != v_i.end(); ++it) {
      Sig(i) = it->getSigma();
      Obs(i++) = it->getMean(); //equivalente a Obs(i) = it -> GetMean(); i++;
    }

    Cov.ResizeTo(n, n);
    for(int i = 0; i < n; i++)
      for(int j = 0; j < n; j++)
	      Cov(i,j) = Sig(i)*corr_i(i,j)*Sig(j);

    //norm = 1./sqrt(pow(2.*M_PI,n)*Cov.Determinant()); //Fattore di Normalizzazione inutile per il fattore di Bayes

    // Check covariance is positive definite
    TMatrixDSymEigen covES(Cov);
    TVectorD egval(covES.GetEigenValues());
    unsigned int EVbad = 0;
    for (unsigned int i = 0; i < n; i++) {
        if (egval(i) <= 0.) {
            EVbad++;
        }
    }
    if (EVbad > 0) {
        std::cout << "WARNING: Covariance matrix of the correlated observables is not a positive definite matrix!" << std::endl;
        std::cout << "("<< EVbad <<" non positive eigenvalue(s).)" << std::endl;
            sleep(2);
        }


    Cov.InvertFast();

  }

CorrelatedGaussianObservables::CorrelatedGaussianObservables(vector<dato> v_i,
        const TMatrixDSym& corr_1, const TMatrixDSym& corr_2)
  {
    Int_t n = v_i.size(), i=0;
    Obs.ResizeTo(n);
    setAngles(v_i);
    TVectorD Sig1(n), Sig2(n);

    for(vector<dato>::iterator it = v_i.begin(); it != v_i.end(); ++it) {
      Sig1(i) = it->getSigma1();
      Sig2(i) = it->getSigma2();
      Obs(i++) = it->getMean();
    }

    Cov.ResizeTo(n, n);
    for(int i = 0; i < n; i++)
      for(int j = 0; j < n; j++)
	      Cov(i,j) = Sig1(i)*corr_1(i,j)*Sig1(j) + Sig2(i)*corr_2(i,j)*Sig2(j);

    //    norm = 1./sqrt(pow(2.*M_PI,n)*Cov.Determinant());

    // Check covariance is positive definite
    TMatrixDSymEigen covES(Cov);
    TVectorD egval(covES.GetEigenValues());
    unsigned int EVbad = 0;
    for (unsigned int i = 0; i < n; i++) {
        if (egval(i) <= 0.) {
            EVbad++;
        }
    }
    if (EVbad > 0) {
        std::cout << "WARNING: Covariance matrix of the correlated observables is not a positive definite matrix!" << std::endl;
        std::cout << "("<< EVbad <<" non positive eigenvalue(s).)" << std::endl;
            sleep(2);
        }


    Cov.InvertFast(); //Calcola l'inversa

  }

CorrelatedGaussianObservables::CorrelatedGaussianObservables(vector<dato> v_i,
        const TMatrixDSym& corr_1, const TMatrixDSym& corr_2, const TMatrixDSym& corr_3)
  {
    Int_t n = v_i.size(), i=0;
    Obs.ResizeTo(n);
    setAngles(v_i);
    TVectorD Sig1(n), Sig2(n), Sig3(n);

    for(vector<dato>::iterator it = v_i.begin(); it != v_i.end(); ++it) {
      Sig1(i) = it->getSigma1();
      Sig2(i) = it->getSigma2();
      Sig3(i) = it->getSigma3();
      Obs(i++) = it->getMean();
    }

    Cov.ResizeTo(n, n);
    for(int i = 0; i < n; i++)
      for(int j = 0; j < n; j++)
	      Cov(i,j) = Sig1(i)*corr_1(i,j)*Sig1(j) + Sig2(i)*corr_2(i,j)*Sig2(j) + Sig3(i)*corr_3(i,j)*Sig3(j);

    //    norm = 1./sqrt(pow(2.*M_PI,n)*Cov.Determinant());

    // Check covariance is positive definite
    TMatrixDSymEigen covES(Cov);
    TVectorD egval(covES.GetEigenValues());
    unsigned int EVbad = 0;
    for (unsigned int i = 0; i < n; i++) {
        if (egval(i) <= 0.) {
            EVbad++;
        }
    }
    if (EVbad > 0) {
        std::cout << "WARNING: Covariance matrix of the correlated observables is not a positive definite matrix!" << std::endl;
        std::cout << "("<< EVbad <<" non positive eigenvalue(s).)" << std::endl;
            sleep(2);
        }
    
    Cov.InvertFast(); //Calcola l'inversa

  }


void CorrelatedGaussianObservables::setAngles(const vector<dato>& v_i)
{
    Angle.clear();
    for (const auto& d : v_i)
        Angle.push_back(d.isAngle());
}

double CorrelatedGaussianObservables::residual(const TVectorD& v, int i) const
{
    const double r = v(i) - Obs(i);
    return Angle.at(i) ? std::remainder(r, 2. * M_PI) : r;
}

double CorrelatedGaussianObservables::logweight(const TVectorD& v) const {
    int n = Obs.GetNrows();
    double chisq = 0.;

    if (n != v.GetNrows()) {
      cout << "Errore in getWeight()" << endl;
      exit(EXIT_FAILURE);
    }
    TVectorD r(n);
    for(int i = 0; i < n; i++)
      r(i) = residual(v, i);
    for(int i = 0; i < n; i++)
      for(int j = 0; j < n; j++)
	      chisq += r(i)*Cov(i,j)*r(j);

    return(-0.5*chisq);
  }

std::vector<double> CorrelatedGaussianObservables::computeLeaveOneOutWeights(const TVectorD& v) const
{
    if (v.GetNrows() != Obs.GetNrows())
        throw std::invalid_argument("Correlated likelihood-weight vector has the wrong size");
    std::vector<double> weights(1, logweight(v));
    TVectorD r(Obs.GetNrows());
    for (int i = 0; i < Obs.GetNrows(); ++i)
        r(i) = residual(v, i);
    // Member i: the conditional log weight of observable i given the others in the set,
    // log p(d_i | d_{-i}) = -1/2 (P r)_i^2 / P_ii, with P = C^-1 and the constant omitted as in
    // logweight(). block - member_i is the log weight of the set without observable i (its
    // reduced covariance re-inverted), which is what leaving observable i out requires.
    for (int i = 0; i < Obs.GetNrows(); ++i) {
        double projected = 0.;
        for (int j = 0; j < Obs.GetNrows(); ++j)
            projected += 0.5*(Cov(i,j)+Cov(j,i))*r(j);
        weights.push_back(Cov(i,i) > 0. ? -0.5*projected*projected/Cov(i,i) : 0.);
    }
    return weights;
}
