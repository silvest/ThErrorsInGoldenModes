/*
 * File:   CorrelatedGaussianObservables.h
 * Author: silvest
 *
 * Created on January 21, 2014, 12:14 PM
 */

#ifndef CORRELATEDGAUSSIANOBSERVABLES_H
#define	CORRELATEDGAUSSIANOBSERVABLES_H

#include <TVectorD.h>
#include <TMatrixD.h>
#include <vector>
#include <cstdlib>
#include "dato.h"

using namespace std;

class CorrelatedGaussianObservables {
public:
  virtual ~CorrelatedGaussianObservables() {};
  CorrelatedGaussianObservables(vector<dato> v_i, const TMatrixDSym& corr_1, const TMatrixDSym& corr_2, const TMatrixDSym& corr_3) ;
  CorrelatedGaussianObservables(vector<dato> v_i, const TMatrixDSym& corr_1, const TMatrixDSym& corr_2) ;
  CorrelatedGaussianObservables(vector<dato> v_i, const TMatrixDSym& corr_i) ;
  CorrelatedGaussianObservables(const CorrelatedGaussianObservables& orig)
  :Obs(orig.getObs()),Cov(orig.getCov()),Angle(orig.Angle) {};

  const TVectorD& getObs() const { return Obs; }

  const TMatrixDSym& getCov() const { return Cov; }

  const size_t getNObs() const { return Obs.GetNoElements(); }

  // True for entries built with dato::asAngle().
  bool isAngle(size_t i) const { return Angle.at(i); }

  // Prediction minus mean; for angles, the representative in (-pi, pi].
  double residual(const TVectorD& v, int i) const;

  double logweight(const TVectorD& v) const;
  // As in HEPfit: the full block, then for each member the conditional log weight
  // log p(d_i | d_{-i}) = -1/2 (C^-1 r)_i^2 / (C^-1)_ii (constant omitted, as in logweight()).
  // block - member_i is the log weight of the set without member i (marginal deletion);
  // the members do not add up to the block.
  std::vector<double> computeLeaveOneOutWeights(const TVectorD& v) const;

private:
  TVectorD Obs;
  TMatrixDSym Cov;
  std::vector<bool> Angle;
  void setAngles(const vector<dato>& v_i);
};

#endif	/* CORRELATEDGAUSSIANOBSERVABLES_H */
