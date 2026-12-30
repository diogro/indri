// The permutations of indri_mgp(): the largest singular value of an
// association matrix, after earlier dimensions are taken out.

#include "common.h"
#include "indri.h"

using namespace indri;

// For each k in `dims`, the largest singular value of M (I - Q_k Q_k'), with
// Q_k the first k - 1 columns of the orthonormal Q. The value comes from the
// smaller of the two crossproducts, which each dimension changes by a term of
// rank one or two. Where little of M is left, squares lose too many digits and
// the singular values are taken from the matrix itself.
extern "C" SEXP indri_mgp_values(SEXP M_, SEXP Q_, SEXP dims_) {
  return guarded("permutation", [&]() -> SEXP {
    Mat M = matrix(M_);
    const MapMat Q = matrix(Q_);
    const R_xlen_t n = Rf_xlength(dims_);
    const bool wide = M.rows() < M.cols();
    Mat S = wide ? Mat(M * M.transpose()) : Mat(M.transpose() * M);
    const double all = S.trace();
    Vec out(n);
    Index removed = 0;
    for (R_xlen_t i = 0; i < n; ++i) {
      for (; removed < INTEGER(dims_)[i] - 1; ++removed) {
        const Vec q = Q.col(removed);
        const Vec Mq = M * q;
        if (wide) {
          S.noalias() -= Mq * Mq.transpose();
        } else {
          const Vec Sq = S * q;
          S.noalias() -= Sq * q.transpose();
          S.noalias() -= q * Sq.transpose();
          S.noalias() += q.dot(Sq) * q * q.transpose();
        }
        M.noalias() -= Mq * q.transpose();
      }
      const Eigen::SelfAdjointEigenSolver<Mat> e(S, Eigen::EigenvaluesOnly);
      const double top = e.eigenvalues()(S.rows() - 1);
      out(i) = top > 1e-8 * all
                   ? std::sqrt(top)
                   : Eigen::BDCSVD<Mat>(M).singularValues()(0);
    }
    return wrap(out);
  });
}
