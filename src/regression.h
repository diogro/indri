// Small regressions shared by the scans.
#ifndef INDRI_REGRESSION_H
#define INDRI_REGRESSION_H

#include "common.h"

namespace indri {

const double kInX = 1e-12;         // share of a term's square left outside X
const double kCollinear = 1e-10;   // smallest / largest eigenvalue of the
                                   // correlation matrix of the terms

using Flags = Eigen::Array<bool, Eigen::Dynamic, 1>;

// Takes the part in the span of X off the columns of T, without weights. TRUE
// for the columns with something left. `XX_inv_Xt` is (X'X)^-1 X'.
inline Flags project_off(const Eigen::Ref<const Mat>& X, const Mat& XX_inv_Xt,
                         Mat& T) {
  const Arr before = T.colwise().squaredNorm().transpose();
  const Mat b = XX_inv_Xt * T;
  T.noalias() -= X * b;
  const Arr after = T.colwise().squaredNorm().transpose();
  return after > kInX * before;
}

inline Mat left_inverse(const Eigen::Ref<const Mat>& X) {
  return Mat(X.transpose() * X).llt().solve(Mat(X.transpose()));
}

// Solves S b = r for terms with a positive definite S. FALSE when they are
// collinear. `fall` is r' S^-1 r, the fall in the residual sum of squares.
inline bool solve_terms(const Mat& S, const Vec& r, Vec& b, double& fall) {
  const Index n = S.rows();
  for (Index k = 0; k < n; ++k)
    if (!(S(k, k) > 0.0)) return false;
  if (n == 1) {
    b(0) = r(0) / S(0, 0);
    fall = b(0) * r(0);
    return true;
  }
  const Vec scale = S.diagonal().cwiseSqrt().cwiseInverse();
  const Mat R = scale.asDiagonal() * S * scale.asDiagonal();
  const Eigen::LLT<Mat> llt(R);
  if (llt.info() != Eigen::Success) return false;
  // The eigenvalues sum to n, so the smallest is at least
  // |R| ((n - 1) / n)^(n - 1), and the largest at most n. Only a determinant
  // too small for this bound needs the eigenvalues themselves.
  const double det =
      Mat(llt.matrixL()).diagonal().array().square().prod();
  const double m = static_cast<double>(n);
  if (!(det * std::pow((m - 1.0) / m, m - 1.0) > kCollinear * m)) {
    const Eigen::SelfAdjointEigenSolver<Mat> e(R, Eigen::EigenvaluesOnly);
    if (!(e.eigenvalues()(0) >= kCollinear * e.eigenvalues()(n - 1)))
      return false;
  }
  const Vec scaled = scale.asDiagonal() * r;
  b = llt.solve(scaled);
  fall = b.dot(scaled);
  b = scale.asDiagonal() * b;
  return true;
}

}  // namespace indri

#endif
