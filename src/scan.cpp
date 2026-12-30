// The association scans without extra random effects: the rotation by the
// eigenvectors of A, REML for the variance ratio, and the weighted regressions
// of every rotated column on every marker. See R/gwas.R for the model.
//
// After the rotation, column c of the response (a whitened trait) has
// independent errors with weights w_c, and marker terms T_1..T_K (dosage,
// dominance, interactions, founders) join the fixed effects X. With X absorbed,
// the regression of column c on the terms needs only
//   S_kl = T_k' P_c T_l = (T_k o T_l)' w_c - (X'W_c T_k)' (X'W_c X)^-1 (X'W_c T_l),
//   r_k  = T_k' W_c r0_c,
// with r0_c the residuals of the null model. For a block of markers and a block
// of columns, each of these is an entry of a matrix product,
//   T_k' [w_c o r0_c, w_c o x_1, ..., w_c o x_J]  and  (T_k o T_l)' [w_c],
// so all columns are fitted at once and nearly all the time goes to products.
//
// The terms are first projected off X without weights. The fits are unchanged,
// S loses no digits to the mean of a term, and a term that is a combination of
// the columns of X shows as one with nothing left.

#include "indri.h"
#include "regression.h"

namespace {

using namespace indri;

const Index kMarkers = 128;        // markers per task
const Index kColumns = 32;         // response columns per product

// The fits of one subset of the terms, column by marker.
struct Fits {
  std::vector<Index> terms;
  double* q;       // residual sum of squares
  double* beta;    // column x marker x term
  int* ok;
};

// Half the restricted deviance of the columns of Y with variances
// lambda d_c + delta, sigma^2 profiled over the columns.
class Ratio {
 public:
  Ratio(const Mat& Y, const Mat& X, const MapVec& lambda)
      : Y_(Y), X_(X), lambda_(lambda) {}

  // adds column c to the sums q and logdet
  void add(Index c, double d, double delta, double& q, double& logdet) const {
    const Arr v = lambda_.array() * d + delta;
    const Arr w = v.inverse();
    const Mat WX = w.matrix().asDiagonal() * X_;
    const Eigen::LLT<Mat> A(X_.transpose() * WX);
    if (A.info() != Eigen::Success)
      throw std::runtime_error("the fixed effects are collinear");
    const Vec b = A.solve(WX.transpose() * Y_.col(c));
    q += ((Y_.col(c) - X_ * b).array().square() * w).sum();
    logdet += v.log().sum() +
              2.0 * Mat(A.matrixL()).diagonal().array().log().sum();
  }

 private:
  const Mat& Y_;
  const Mat& X_;
  const MapVec& lambda_;
};

}  // namespace

// Q'M, for the N x n matrix Q and the columns of M.
extern "C" SEXP indri_rotate(SEXP Q_, SEXP M_, SEXP threads_) {
  return guarded("rotation", [&]() -> SEXP {
    const MapMat Q = matrix(Q_), M = matrix(M_);
    if (Q.rows() != M.rows()) throw std::runtime_error("sizes do not match");
    const int threads = Rf_asInteger(threads_);
    SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(Q.cols()),
                                      static_cast<int>(M.cols())));
    Eigen::Map<Mat> R(REAL(out), Q.cols(), M.cols());
    const Index block = 256, n = (M.cols() + block - 1) / block;
    parallel_for(n, threads, [&](Index b) {
      const Index at = b * block, size = std::min(block, M.cols() - at);
      R.middleCols(at, size).noalias() = Q.transpose() * M.middleCols(at, size);
    });
    UNPROTECT(1);
    return out;
  });
}

// The variance ratio delta by REML, for all columns together (one value) or
// for each on its own.
extern "C" SEXP indri_scan_delta(SEXP Y_, SEXP X_, SEXP lambda_, SEXP d_,
                                 SEXP each_, SEXP threads_) {
  return guarded("REML for delta", [&]() -> SEXP {
    const Mat X = matrix(X_);
    Mat Y = matrix(Y_);
    const MapVec lambda = vector(lambda_), d = vector(d_);
    const int threads = Rf_asInteger(threads_);
    const Index C = Y.cols();
    // the criterion does not see the part of Y in X; without it, no digits are
    // lost to the means
    Y -= Mat(X * X.householderQr().solve(Y));
    const Ratio ratio(Y, X, lambda);
    const auto search = [&](const std::vector<Index>& columns, int threads) {
      const double df = static_cast<double>(
          static_cast<Index>(columns.size()) * (Y.rows() - X.cols()));
      const Index size = 8, n = static_cast<Index>(columns.size());
      const Index blocks = (n + size - 1) / size;
      return std::exp(minimise(-12.0, 12.0, 1e-9, [&](double log_delta) {
        const double delta = std::exp(log_delta);
        std::vector<double> q(blocks, 0.0), logdet(blocks, 0.0);
        parallel_for(blocks, threads, [&](Index b) {
          for (Index i = b * size; i < std::min(n, (b + 1) * size); ++i)
            ratio.add(columns[i], d(columns[i]), delta, q[b], logdet[b]);
        });
        double q_all = 0.0, logdet_all = 0.0;
        for (Index b = 0; b < blocks; ++b) {
          q_all += q[b];
          logdet_all += logdet[b];
        }
        return 0.5 * (logdet_all + df * std::log(q_all / df));
      }));
    };
    Vec out;
    if (Rf_asLogical(each_)) {
      out.resize(C);
      parallel_for(C, threads, [&](Index c) { out(c) = search({c}, 1); });
    } else {
      std::vector<Index> all(C);
      for (Index c = 0; c < C; ++c) all[c] = c;
      out = Vec::Constant(1, search(all, threads));
    }
    return wrap(out);
  });
}

// The nested fits of a chunk of markers: for each subset of the rotated terms
// and each column, the residual sum of squares, the coefficients and whether
// the terms are estimable.
extern "C" SEXP indri_scan_nested(SEXP terms_, SEXP W_, SEXP r0_, SEXP X_,
                                  SEXP XWX_inv_, SEXP q0_, SEXP subsets_,
                                  SEXP threads_) {
  return guarded("scan", [&]() -> SEXP {
    const std::vector<MapMat> T = matrices(terms_);
    const std::vector<MapMat> XWX_inv = matrices(XWX_inv_);
    const MapMat W = matrix(W_), r0 = matrix(r0_), X = matrix(X_);
    const MapVec q0 = vector(q0_);
    const int threads = Rf_asInteger(threads_);
    const Index N = W.rows(), C = W.cols(), J = X.cols();
    const Index K = static_cast<Index>(T.size()), M = T[0].cols();
    const Mat XX_inv_Xt = left_inverse(X);

    const R_xlen_t n_subsets = Rf_xlength(subsets_);
    std::vector<Fits> fits(n_subsets);
    SEXP out = PROTECT(Rf_allocVector(VECSXP, n_subsets));
    for (R_xlen_t s = 0; s < n_subsets; ++s) {
      SEXP which = VECTOR_ELT(subsets_, s);
      const Index size = Rf_xlength(which);
      SEXP fit = PROTECT(named_list({"q", "ok", "beta"}));
      SEXP q = Rf_allocMatrix(REALSXP, static_cast<int>(C), static_cast<int>(M));
      SET_VECTOR_ELT(fit, 0, q);
      SEXP ok = Rf_allocMatrix(LGLSXP, static_cast<int>(C), static_cast<int>(M));
      SET_VECTOR_ELT(fit, 1, ok);
      SEXP beta = Rf_alloc3DArray(REALSXP, static_cast<int>(C),
                                  static_cast<int>(M), static_cast<int>(size));
      SET_VECTOR_ELT(fit, 2, beta);
      SET_VECTOR_ELT(out, s, fit);
      UNPROTECT(1);
      std::fill(REAL(q), REAL(q) + C * M, NA_REAL);
      std::fill(LOGICAL(ok), LOGICAL(ok) + C * M, 0);
      std::fill(REAL(beta), REAL(beta) + C * M * size, NA_REAL);
      fits[s].q = REAL(q);
      fits[s].ok = LOGICAL(ok);
      fits[s].beta = REAL(beta);
      for (Index k = 0; k < size; ++k)
        fits[s].terms.push_back(INTEGER(which)[k] - 1);
    }

    const auto markers = [&](Index task) {
      const Index at = task * kMarkers, m = std::min(kMarkers, M - at);
      std::vector<Mat> t(K);
      std::vector<Flags> outside(K);
      for (Index k = 0; k < K; ++k) {
        t[k] = T[k].middleCols(at, m);
        outside[k] = project_off(X, XX_inv_Xt, t[k]);
      }
      std::vector<Mat> squares;
      for (Index k = 0; k < K; ++k)
        for (Index l = k; l < K; ++l) squares.push_back(t[k].cwiseProduct(t[l]));

      std::vector<Mat> cross(K), weighted(squares.size()), H(K), HA(K);
      std::vector<Vec> S(squares.size());
      Mat B, Ss;
      Vec rs, b;
      for (Index c0 = 0; c0 < C; c0 += kColumns) {
        const Index n = std::min(kColumns, C - c0);
        const auto w = W.middleCols(c0, n);
        B.resize(N, n * (1 + J));
        B.leftCols(n) = w.cwiseProduct(r0.middleCols(c0, n));
        for (Index j = 0; j < J; ++j)
          B.middleCols(n * (1 + j), n) = X.col(j).asDiagonal() * w;
        for (Index k = 0; k < K; ++k) cross[k].noalias() = t[k].transpose() * B;
        for (size_t p = 0; p < squares.size(); ++p)
          weighted[p].noalias() = squares[p].transpose() * w;
        for (Index c = 0; c < n; ++c) {
          for (Index k = 0; k < K; ++k) {
            H[k].resize(m, J);
            for (Index j = 0; j < J; ++j)
              H[k].col(j) = cross[k].col(n * (1 + j) + c);
            HA[k].noalias() = H[k] * XWX_inv[c0 + c];
          }
          for (Index k = 0, p = 0; k < K; ++k)
            for (Index l = k; l < K; ++l, ++p)
              S[p] = weighted[p].col(c) - H[k].cwiseProduct(HA[l]).rowwise().sum();
          for (const Fits& f : fits) {
            const Index size = static_cast<Index>(f.terms.size());
            Ss.resize(size, size);
            rs.resize(size);
            b.resize(size);
            for (Index i = 0; i < m; ++i) {
              bool usable = true;
              for (Index a = 0; a < size; ++a) {
                const Index k = f.terms[a];
                usable = usable && outside[k](i);
                rs(a) = cross[k](i, c);
                for (Index e = 0; e <= a; ++e) {
                  const Index lo = std::min(k, f.terms[e]),
                              hi = std::max(k, f.terms[e]);
                  // position of (lo, hi) in the upper triangle, by rows
                  Ss(a, e) = Ss(e, a) =
                      S[lo * K - lo * (lo - 1) / 2 + hi - lo](i);
                }
              }
              double fall;
              if (!usable || !solve_terms(Ss, rs, b, fall)) continue;
              const Index cell = (at + i) * C + c0 + c;
              f.ok[cell] = 1;
              f.q[cell] = q0(c0 + c) - fall;
              for (Index a = 0; a < size; ++a)
                f.beta[cell + a * C * M] = b(a);
            }
          }
        }
      }
    };
    parallel_for((M + kMarkers - 1) / kMarkers, threads, markers);
    UNPROTECT(1);
    return out;
  });
}
