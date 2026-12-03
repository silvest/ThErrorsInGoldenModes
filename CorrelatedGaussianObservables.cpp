#include "CorrelatedGaussianObservables.h"
#include <TMatrixDSymEigen.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <TDecompChol.h>
#include <sstream>

namespace {
// Inverts the covariance through the Cholesky decomposition of the correlation matrix
// R = S^-1 C S^-1, with S = diag(sqrt(C_ii)): C^-1 = S^-1 R^-1 S^-1.
// ROOT's InvertFast() uses Cramer's rule up to 6x6 and, for larger matrices, an LU
// decomposition that declares a pivot below DBL_EPSILON singular (an absolute threshold)
// and then leaves the matrix unchanged: for a set of more than six observables with small
// errors the covariance itself would be used as its inverse, with only a ROOT error message.
// R has entries of order 1, and its Cholesky decomposition exists only if it is positive
// definite, which is now required.
void invertCovariance(TMatrixDSym& Cov, const TVectorD& Obs)
{
    const int n = Cov.GetNrows();
    std::ostringstream set;
    set << "the set of " << n << " correlated observables with central values";
    for (int i = 0; i < n; i++) set << " " << Obs(i);

    TVectorD s(n);
    for (int i = 0; i < n; i++) {
        if (!(Cov(i, i) > 0.))
            throw std::runtime_error("CorrelatedGaussianObservables: non-positive variance in " + set.str());
        s(i) = std::sqrt(Cov(i, i));
    }
    TMatrixDSym R(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            R(i, j) = 0.5 * (Cov(i, j) + Cov(j, i)) / (s(i) * s(j));

    TDecompChol chol(R);
    if (!chol.Decompose()) {
        TMatrixDSymEigen RES(R);
        const TVectorD egval(RES.GetEigenValues());
        double minEigenvalue = egval(0);
        for (int i = 1; i < n; i++) minEigenvalue = std::min(minEigenvalue, egval(i));
        std::ostringstream out;
        out << "CorrelatedGaussianObservables: the covariance matrix of " << set.str()
            << " is not positive definite (smallest eigenvalue of its correlation matrix " << minEigenvalue << ")";
        throw std::runtime_error(out.str());
    }
    TMatrixDSym Rinv(n);
    if (!chol.Invert(Rinv))
        throw std::runtime_error("CorrelatedGaussianObservables: inversion failed for " + set.str());
    // symmetrised: the inverse is computed column by column
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Cov(i, j) = 0.5 * (Rinv(i, j) + Rinv(j, i)) / (s(i) * s(j));
}
}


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

    invertCovariance(Cov, Obs);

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

    invertCovariance(Cov, Obs);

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

    invertCovariance(Cov, Obs);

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
