// The covariance of a scan with extra random effects, in the rotated space.
//
//   V = D + sum_r (C_r (x) Z_r Z_r'),  D diagonal, D_c = lambda d_c + delta
// for the whitened trait c. The levels of all terms are the l columns of Z, and
// C_r = L_r L_r'. For vectors that belong to one trait each, a in trait c and b
// in trait e, everything goes through h_c(a) = Z' D_c^-1 a:
//   a' V^-1 b = [c = e] a' D_c^-1 b - h_c(a)' B_ce h_e(b),
// with B = F S^-1 F', S = I + F' (+_c Z' D_c^-1 Z) F and F the P l x w matrix of
// the loadings L_r[c, ] (x) I. B has P x P blocks of l x l. Each marker term
// then costs O(P l^2), against O(w^2) = O(P^2 l^2) for a solve with S.
#ifndef INDRI_SCAN_RANDOM_H
#define INDRI_SCAN_RANDOM_H

#include "regression.h"

namespace indri {

class Background {
 public:
  Background(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP Z, SEXP loadings,
             int threads);

  // The null fit at `delta`; returns the REML criterion. `full` also makes
  // what the scans need: B and its products with X and y.
  double fit(double delta, bool full);

  Index N() const { return y.rows(); }
  Index P() const { return y.cols(); }
  Index J() const { return X.cols(); }
  Index l() const { return Z.cols(); }

  Mat y, X;           // y with the part in X taken off; b0 holds that part
  Mat b0;
  Vec lambda, d;
  Mat Z;
  double delta = 0.0;

  Mat Dinv;
  Mat B, BX;          // P l x P l, and B +_c h_c(X): P l x P J
  Vec By;
  Mat XX, XX_inv;     // X'V^-1 X for the stacked traits, P J x P J
  Vec Xy, beta;
  double yy = 0.0, q0 = 0.0;
  double logdet = 0.0;   // log |V|

 private:
  // F' restricted to trait c, times an l x n matrix: w x n
  Mat lift(Index c, const Mat& H) const;

  int threads_;
  std::vector<Mat> loadings_;       // P x (columns kept) per term
  std::vector<Index> first_, levels_;
  Index w_ = 0;
};

}  // namespace indri

#endif
