// The reml engine's block fit: value, gradient and curvature of the restricted
// likelihood, and the Newton iterations on them. The model and the notation
// are described at the top of R/engine-reml.R; what is added here is how the
// algebra is arranged.
//
// On the diagonal scale the covariance of trait a is D_a = I + d_a Lambda. The
// fixed effects are the same for every trait, so they are absorbed trait by
// trait:
//   P_a = W_a - W_a X (X'W_a X)^-1 X'W_a,   W_a = D_a^-1.
// The gaps and the levels of the random terms are left as columns
// l_c (x) V[, v(c)], with the trait loading l_c and the vector v(c):
//   H = sum_a (l_a l_a') o S_a[v, v] + penalty,   S_a = V'P_a V.
// Without gaps and random terms H is empty and a fit never leaves k small
// J x J systems.
//
// For two traits P_a - P_b = (d_b - d_a) P_a Lambda P_b, and
// P_a P_b = P_b - d_a P_a Lambda P_b, so the traces of the gradient need no
// crossproduct beyond S_a and T_a = V'P_a Lambda P_a V.
//
// Eigen does the linear algebra, so the speed does not depend on the BLAS R
// was built with, and no BLAS threads are started.

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <Eigen/Dense>

#define R_NO_REMAP
#define STRICT_R_HEADERS
#include <R.h>
#include <Rinternals.h>

#include "reml.h"

namespace {

using Eigen::Index;
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;
using Arr = Eigen::ArrayXd;
using Eigen::Lower;
using Eigen::Upper;

const double kInf = std::numeric_limits<double>::infinity();

struct Term {
  Index vectors;   // first of its columns of V
  Index levels;
  Index columns;   // first of its columns of U
};

struct Data {
  Vec lambda;
  Mat Y, X, V;
  std::vector<int> vector_of;   // the column of V behind each column of U
  std::vector<int> gap_trait;
  std::vector<Term> terms;
  double floor;                 // E = L_E L_E' + floor I
  double df;
  Index N() const { return Y.rows(); }
  Index k() const { return Y.cols(); }
  Index J() const { return X.cols(); }
  Index u() const { return static_cast<Index>(vector_of.size()); }
  Index covs() const { return static_cast<Index>(terms.size()) + 2; }
  Index entries() const { return k() * (k() + 1) / 2; }
};

// Inverse of a lower triangular matrix, in place, by halves.
void invert_lower(Eigen::Ref<Mat> L) {
  const Index n = L.rows();
  if (n <= 24) {
    Mat inv = Mat::Identity(n, n);
    L.triangularView<Lower>().solveInPlace(inv);
    L.triangularView<Lower>() = inv;
    return;
  }
  const Index p = n / 2, q = n - p;
  // -L22^-1 L21 L11^-1
  Mat B = L.bottomLeftCorner(q, p);
  L.topLeftCorner(p, p).triangularView<Lower>()
      .solveInPlace<Eigen::OnTheRight>(B);
  L.bottomRightCorner(q, q).triangularView<Lower>().solveInPlace(B);
  L.bottomLeftCorner(q, p) = -B;
  invert_lower(L.topLeftCorner(p, p));
  invert_lower(L.bottomRightCorner(q, q));
}

// out += L'L for a lower triangular L, lower triangle only, by halves.
void add_crossprod_lower(const Eigen::Ref<const Mat>& L, Eigen::Ref<Mat> out) {
  const Index n = L.rows();
  if (n <= 24) {
    const Mat full = L.triangularView<Lower>();
    out.triangularView<Lower>() += full.transpose() * full;
    return;
  }
  const Index p = n / 2, q = n - p;
  add_crossprod_lower(L.topLeftCorner(p, p), out.topLeftCorner(p, p));
  out.topLeftCorner(p, p).selfadjointView<Lower>()
      .rankUpdate(L.bottomLeftCorner(q, p).transpose());
  Mat B = L.bottomLeftCorner(q, p);
  B = L.bottomRightCorner(q, q).triangularView<Lower>().transpose() * B;
  out.bottomLeftCorner(q, p) += B;
  add_crossprod_lower(L.bottomRightCorner(q, q), out.bottomRightCorner(q, q));
}

void mirror_lower(Mat& M) {
  M.triangularView<Eigen::StrictlyUpper>() = M.transpose();
}

// One parameter point and everything computed at it.
struct State {
  Vec par;
  std::vector<Mat> L, cov;
  Vec d;
  Mat Tr;                       // T E T' = I, T G T' = diag(d)
  double value = kInf;
  // per trait of the diagonal scale
  Mat W, Z;                     // N x k
  std::vector<Eigen::LLT<Mat>> F11;
  Mat g1;                       // J x k, X'W_a z_a
  std::vector<Mat> F12;         // J x nv, X'W_a V
  std::vector<Mat> S;           // nv x nv
  Mat loads;                    // k x u
  Mat H;                        // its Cholesky factor, lower
  Vec beta;
  // derivatives
  Mat Py;                       // N x k, diagonal scale
  std::vector<Mat> score;
  Vec gradient;
  // in the lower-triangle entries of the covariances
  Vec entry_gradient;
  Mat information;              // average information
  Mat observed;                 // observed information, without gaps or terms
};

class Reml {
 public:
  explicit Reml(const Data& data) : D(data) {
    const Index k = D.k(), J = D.J();
    for (Index i = 0; i < k; ++i)
      for (Index j = 0; j <= i; ++j) {
        row.push_back(i);
        col.push_back(j);
      }
    XX.resize(D.N(), J * (J + 1) / 2);
    for (Index i = 0, c = 0; i < J; ++i)
      for (Index j = 0; j <= i; ++j)
        XX.col(c++) = D.X.col(i).cwiseProduct(D.X.col(j));
  }

  // Minus the REML log-likelihood, without its constant. False when the
  // matrices cannot be factorised there.
  bool value(const Vec& par, State& s) const;
  void gradient(State& s) const;
  void curvature(State& s) const;

  const Data& D;
  std::vector<Index> row, col;  // lower triangle, row by row

 private:
  // symmetric matrix from its lower triangle, row by row
  static Mat unpack(const Eigen::Ref<const Vec>& v, Index n) {
    Mat M(n, n);
    for (Index i = 0, c = 0; i < n; ++i)
      for (Index j = 0; j <= i; ++j) M(i, j) = M(j, i) = v[c++];
    return M;
  }

  Mat XX;                       // products of the columns of X, pair by pair
};

// sum(log(w)) for w >= 1, taking the logarithm of products of eight
double sum_log(const Eigen::Ref<const Vec>& w) {
  const Index n = w.size() / 8;
  double sum = w.tail(w.size() - 8 * n).array().log().sum();
  if (w.maxCoeff() > 1e30) return w.array().log().sum();
  if (n)
    sum += (w.segment(0, n).array() * w.segment(n, n).array() *
            w.segment(2 * n, n).array() * w.segment(3 * n, n).array() *
            w.segment(4 * n, n).array() * w.segment(5 * n, n).array() *
            w.segment(6 * n, n).array() * w.segment(7 * n, n).array())
               .log().sum();
  return sum;
}

bool Reml::value(const Vec& par, State& s) const {
  const Index N = D.N(), k = D.k(), J = D.J(), u = D.u(), nv = D.V.cols();
  const Index m = D.entries(), nc = D.covs();
  s.value = kInf;
  s.par = par;
  if (!par.allFinite()) return false;
  s.L.resize(nc);
  s.cov.resize(nc);
  for (Index r = 0; r < nc; ++r) {
    s.L[r].setZero(k, k);
    for (Index a = 0; a < m; ++a) s.L[r](row[a], col[a]) = par[r * m + a];
    s.cov[r].noalias() = s.L[r] * s.L[r].transpose();
  }
  s.cov[nc - 1].diagonal().array() += D.floor;

  Eigen::LLT<Mat> E(s.cov[nc - 1]);
  if (E.info() != Eigen::Success) return false;
  Mat Ci = E.matrixL();
  const double log_E = Ci.diagonal().array().log().sum();
  invert_lower(Ci);
  Ci.triangularView<Eigen::StrictlyUpper>().setZero();
  const Mat half = Ci * s.L[0];
  Eigen::SelfAdjointEigenSolver<Mat> eig(Mat(half * half.transpose()));
  if (eig.info() != Eigen::Success) return false;
  s.d = eig.eigenvalues().cwiseMax(0.0);
  s.Tr.noalias() = eig.eigenvectors().transpose() * Ci;

  s.Z.noalias() = D.Y * s.Tr.transpose();
  s.W.resize(N, k);
  s.F11.resize(k);
  s.g1.resize(J, k);
  s.F12.resize(k);
  s.S.resize(k);
  if (u) {
    s.loads.resize(k, u);
    const Index gaps = static_cast<Index>(D.gap_trait.size());
    for (Index c = 0; c < gaps; ++c) s.loads.col(c) = s.Tr.col(D.gap_trait[c]);
    for (size_t r = 0; r < D.terms.size(); ++r) {
      const Mat TL = s.Tr * s.L[r + 1];
      const Term& term = D.terms[r];
      for (Index t = 0; t < k; ++t)
        s.loads.middleCols(term.columns + t * term.levels, term.levels)
            .colwise() = TL.col(t);
    }
    s.H.setZero(u, u);
    s.beta.setZero(u);
  }

  double value = (N - J) * log_E;
  for (Index a = 0; a < k; ++a) {
    s.W.col(a) = 1.0 + s.d[a] * D.lambda.array();
    value += 0.5 * sum_log(s.W.col(a));
  }
  s.W = s.W.cwiseInverse();
  const Mat WZ = s.W.cwiseProduct(s.Z);
  s.g1.noalias() = D.X.transpose() * WZ;
  const Mat XWX = XX.transpose() * s.W;
  Mat WX, SV, cv;
  Vec b(J);
  for (Index a = 0; a < k; ++a) {
    s.F11[a].compute(unpack(XWX.col(a), J));
    if (s.F11[a].info() != Eigen::Success) return false;
    value += s.F11[a].matrixLLT().diagonal().array().log().sum();
    b = s.g1.col(a);
    s.F11[a].matrixL().solveInPlace(b);
    value += 0.5 * (WZ.col(a).dot(s.Z.col(a)) - b.squaredNorm());
    if (!u) continue;

    WX = s.W.col(a).asDiagonal() * D.X;
    s.F12[a].noalias() = WX.transpose() * D.V;
    SV = s.W.col(a).array().sqrt().matrix().asDiagonal() * D.V;
    s.S[a].setZero(nv, nv);
    s.S[a].selfadjointView<Lower>().rankUpdate(SV.transpose());
    const Mat B = s.F11[a].matrixL().solve(s.F12[a]);
    s.S[a].selfadjointView<Lower>().rankUpdate(B.transpose(), -1.0);
    mirror_lower(s.S[a]);
    cv.noalias() = D.V.transpose() * WZ.col(a);
    cv.noalias() -= B.transpose() * b;
    for (Index j = 0; j < u; ++j) {
      const double* Sj = s.S[a].data() + nv * D.vector_of[j];
      double* Hj = s.H.data() + u * j;
      const double lj = s.loads(a, j);
      for (Index i = j; i < u; ++i)
        Hj[i] += Sj[D.vector_of[i]] * lj * s.loads(a, i);
      s.beta[j] += lj * cv(D.vector_of[j], 0);
    }
  }
  if (u) {
    for (Index j = static_cast<Index>(D.gap_trait.size()); j < u; ++j)
      s.H(j, j) += 1.0;
    Eigen::LLT<Eigen::Ref<Mat>> chol(s.H);
    if (chol.info() != Eigen::Success) return false;
    value += s.H.diagonal().array().log().sum();
    s.H.triangularView<Lower>().solveInPlace(s.beta);
    value -= 0.5 * s.beta.squaredNorm();
    s.H.triangularView<Lower>().transpose().solveInPlace(s.beta);
  }
  if (!std::isfinite(value)) return false;
  s.value = value;
  return true;
}

void Reml::gradient(State& s) const {
  const Index N = D.N(), k = D.k(), J = D.J(), u = D.u(), nv = D.V.cols();
  const Index m = D.entries(), nc = D.covs();
  const double close = 1e-6 * (1.0 + s.d.maxCoeff());

  // P y on the diagonal scale
  Mat B2, VB;
  if (u) {
    B2.setZero(nv, k);
    for (Index c = 0; c < u; ++c)
      B2.row(D.vector_of[c]) += s.beta[c] * s.loads.col(c).transpose();
    VB.noalias() = D.V * B2;
  }
  s.Py.resize(N, k);
  Vec b(J);
  for (Index a = 0; a < k; ++a) {
    b = s.g1.col(a);
    if (u) b.noalias() -= s.F12[a] * B2.col(a);
    s.F11[a].solveInPlace(b);
    s.Py.col(a) = s.Z.col(a);
    s.Py.col(a).noalias() -= D.X * b;
    if (u) s.Py.col(a) -= VB.col(a);
    s.Py.col(a).array() *= s.W.col(a).array();
  }

  // G[a](i, j) = sum of H^-1 o (l_i l_j') o S_a, and the same for T_a
  Mat Hinv, HR;
  std::vector<Mat> G(u ? k : 0);
  if (u) {
    HR = s.H;
    invert_lower(HR);
    Hinv.setZero(u, u);
    add_crossprod_lower(HR, Hinv);
    mirror_lower(Hinv);
  }
  auto contract = [&](const Mat& S) {
    Mat LQ(k, u);
    Vec q(u);
    for (Index j = 0; j < u; ++j) {
      const double* Sj = S.data() + nv * D.vector_of[j];
      const double* hj = Hinv.data() + u * j;
      for (Index i = 0; i < u; ++i) q[i] = hj[i] * Sj[D.vector_of[i]];
      LQ.col(j).noalias() = s.loads * q;
    }
    return Mat(LQ * s.loads.transpose());
  };
  if (u)
    for (Index a = 0; a < k; ++a) G[a] = contract(s.S[a]);

  // V'P_a Lambda P_b V against H^-1, for traits with (nearly) equal d
  auto direct = [&](Index a, Index b) {
    const Arr w = (D.lambda.array() * s.W.col(a).array() * s.W.col(b).array())
                      .sqrt();
    Mat Va = D.V, Vb;
    Va.noalias() -= D.X * s.F11[a].solve(s.F12[a]);
    Va = w.matrix().asDiagonal() * Va;
    Mat T = Mat::Zero(nv, nv);
    if (a == b) {
      T.selfadjointView<Lower>().rankUpdate(Va.transpose());
      mirror_lower(T);
    } else {
      Vb = D.V;
      Vb.noalias() -= D.X * s.F11[b].solve(s.F12[b]);
      Vb = w.matrix().asDiagonal() * Vb;
      T.noalias() = Va.transpose() * Vb;
    }
    return contract(T)(a, b);
  };

  Mat trace_G = Mat::Zero(k, k), trace_E = Mat::Zero(k, k);
  const Mat LW = D.lambda.asDiagonal() * s.W;
  const Mat XLX = XX.transpose() * LW.cwiseProduct(s.W);
  for (Index a = 0; a < k; ++a) {
    const double tr =
        LW.col(a).sum() - s.F11[a].solve(unpack(XLX.col(a), J)).trace();
    trace_G(a, a) = tr;
    trace_E(a, a) = static_cast<double>(N - J) - s.d[a] * tr;
    if (!u) continue;
    for (Index b = 0; b <= a; ++b) {
      const double gap = s.d[a] - s.d[b];
      const double g = (a != b && std::fabs(gap) > close)
                           ? (G[b](a, b) - G[a](a, b)) / gap
                           : direct(a, b);
      const double e = G[b](a, b) - s.d[a] * g;
      trace_G(a, b) -= g;
      trace_E(a, b) -= e;
      if (a != b) {
        trace_G(b, a) -= g;
        trace_E(b, a) -= e;
      }
    }
  }

  auto back = [&](const Mat& M) {
    const Mat out = 0.5 * (s.Tr.transpose() * M * s.Tr);
    return Mat(0.5 * (out + out.transpose()));
  };
  s.score.resize(nc);
  s.score[0] = back(trace_G - s.Py.transpose() * D.lambda.asDiagonal() * s.Py);
  s.score[nc - 1] = back(trace_E - s.Py.transpose() * s.Py);
  for (size_t r = 0; r < D.terms.size(); ++r) {
    // the diagonal blocks of Z'P Z, summed over the levels
    const Term& term = D.terms[r];
    const Index n = term.levels;
    Mat half(u, n * k);
    for (Index a = 0; a < k; ++a)
      for (Index l = 0; l < n; ++l) {
        const double* Sl = s.S[a].data() + nv * (term.vectors + l);
        double* out = half.data() + u * (a * n + l);
        for (Index c = 0; c < u; ++c) out[c] = Sl[D.vector_of[c]] * s.loads(a, c);
      }
    s.H.triangularView<Lower>().solveInPlace(half);
    const Mat ZPy = D.V.middleCols(term.vectors, n).transpose() * s.Py;
    Mat M = -(ZPy.transpose() * ZPy);
    for (Index a = 0; a < k; ++a) {
      M(a, a) += s.S[a].diagonal().segment(term.vectors, n).sum();
      for (Index b = 0; b <= a; ++b) {
        const double t = (half.middleCols(a * n, n).array() *
                          half.middleCols(b * n, n).array()).sum();
        M(a, b) -= t;
        if (a != b) M(b, a) -= t;
      }
    }
    s.score[r + 1] = back(M);
  }

  s.gradient.resize(nc * m);
  s.entry_gradient.resize(nc * m);
  for (Index r = 0; r < nc; ++r) {
    const Mat g = 2.0 * s.score[r] * s.L[r];
    for (Index a = 0; a < m; ++a) {
      s.gradient[r * m + a] = g(row[a], col[a]);
      s.entry_gradient[r * m + a] =
          (row[a] == col[a] ? 1.0 : 2.0) * s.score[r](row[a], col[a]);
    }
  }
}

// The average information of the covariance entries (Gilmour, Thompson and
// Cullis 1995), and the observed information. A working variate
// dC P y is, for each trait of the diagonal scale, a combination of the
// nc * k columns of `B`, so the crossproducts are taken of those.
void Reml::curvature(State& s) const {
  const Index N = D.N(), k = D.k(), J = D.J(), u = D.u(), nv = D.V.cols();
  const Index m = D.entries(), nc = D.covs(), nb = nc * k, np = nc * m;
  const Mat Py = s.Py * s.Tr;                      // on the trait scale
  // M_a = B'P_a B and XB_a = X'W_a B, for B = [Lambda Py, Z_r Z_r'Py, Py]
  std::vector<Mat> Ms(k), XBs(k);
  Mat B, WB;
  Mat LW(N, 3 * k);
  LW.leftCols(k) = s.W;
  LW.middleCols(k, k) = D.lambda.asDiagonal() * s.W;
  LW.rightCols(k) = D.lambda.asDiagonal() * LW.middleCols(k, k);
  if (D.terms.empty()) {
    // crossproducts of Py with weights W_a, Lambda W_a and Lambda^2 W_a, for
    // all traits and weights in one matrix product
    Mat PP(N, m), XP(N, J * k);
    for (Index e = 0; e < m; ++e)
      PP.col(e) = Py.col(row[e]).cwiseProduct(Py.col(col[e]));
    for (Index j = 0; j < k; ++j)
      for (Index x = 0; x < J; ++x)
        XP.col(j * J + x) = D.X.col(x).cwiseProduct(Py.col(j));
    const Mat Q = PP.transpose() * LW;
    const Mat XQ = XP.transpose() * LW.leftCols(2 * k);
    for (Index a = 0; a < k; ++a) {
      Ms[a].resize(nb, nb);
      Ms[a].topLeftCorner(k, k) = unpack(Q.col(2 * k + a), k);
      Ms[a].bottomLeftCorner(k, k) = unpack(Q.col(k + a), k);
      Ms[a].topRightCorner(k, k) = Ms[a].bottomLeftCorner(k, k);
      Ms[a].bottomRightCorner(k, k) = unpack(Q.col(a), k);
      XBs[a].resize(J, nb);
      XBs[a].leftCols(k) = Eigen::Map<const Mat>(XQ.col(k + a).data(), J, k);
      XBs[a].rightCols(k) = Eigen::Map<const Mat>(XQ.col(a).data(), J, k);
    }
  }
  if (u) {
    B.resize(N, nb);
    B.rightCols(k) = Py;
    B.leftCols(k) = D.lambda.asDiagonal() * Py;
    for (size_t r = 0; r < D.terms.size(); ++r) {
      const auto Z = D.V.middleCols(D.terms[r].vectors, D.terms[r].levels);
      B.middleCols((r + 1) * k, k).noalias() = Z * (Z.transpose() * Py);
    }
  }

  // cross(ri, sl)[j, q] = sum_a M_a[ri, sl] T[a, j] T[a, q]
  const Index kk = k * k;
  Mat cross = Mat::Zero(kk, nb * nb);
  Mat VB;
  Mat Uq = Mat::Zero(u, np);
  Mat outer(k, k);
  for (Index a = 0; a < k; ++a) {
    if (u) WB = s.W.col(a).asDiagonal() * B;
    if (!D.terms.empty()) {
      Ms[a].noalias() = B.transpose() * WB;
      XBs[a].noalias() = D.X.transpose() * WB;
    }
    const Mat FXB = s.F11[a].solve(XBs[a]);
    Mat& M = Ms[a];
    M.noalias() -= XBs[a].transpose() * FXB;
    outer.noalias() = s.Tr.row(a).transpose() * s.Tr.row(a);
    cross.noalias() += Eigen::Map<const Vec>(outer.data(), kk) *
                       Eigen::Map<const Eigen::RowVectorXd>(M.data(), nb * nb);
    if (!u) continue;
    VB.noalias() = D.V.transpose() * WB;
    VB.noalias() -= s.F12[a].transpose() * FXB;
    for (Index r = 0; r < nc; ++r)
      for (Index p = 0; p < m; ++p) {
        const Index i = row[p], j = col[p];
        const double* vi = VB.data() + nv * (r * k + i);
        const double* vj = VB.data() + nv * (r * k + j);
        const double ti = i == j ? 0.0 : s.Tr(a, i), tj = s.Tr(a, j);
        double* out = Uq.data() + u * (r * m + p);
        for (Index c = 0; c < u; ++c) {
          const int v = D.vector_of[c];
          out[c] += s.loads(a, c) * (vi[v] * tj + vj[v] * ti);
        }
      }
  }
  auto at = [&](Index bi, Index bj, Index j, Index q) {
    return cross(j + k * q, bi + nb * bj);
  };
  Mat info(np, np);
  for (Index p2 = 0; p2 < np; ++p2) {
    const Index r2 = p2 / m, i2 = row[p2 % m], j2 = col[p2 % m];
    for (Index p1 = p2; p1 < np; ++p1) {
      const Index r1 = p1 / m, i1 = row[p1 % m], j1 = col[p1 % m];
      double v = at(r1 * k + i1, r2 * k + i2, j1, j2);
      if (i1 != j1) v += at(r1 * k + j1, r2 * k + i2, i1, j2);
      if (i2 != j2) v += at(r1 * k + i1, r2 * k + j2, j1, i2);
      if (i1 != j1 && i2 != j2) v += at(r1 * k + j1, r2 * k + j2, i1, i2);
      info(p1, p2) = v;
    }
  }
  if (u) {
    s.H.triangularView<Lower>().solveInPlace(Uq);
    info.triangularView<Lower>() -= Uq.transpose() * Uq;
  }
  info *= 0.5;
  mirror_lower(info);
  s.information = info;

  s.observed = info;
  if (u) return;

  // The observed information is twice the average one minus the expected one,
  //   0.5 tr(P dV_p P dV_q) = 0.5 sum_ab A_p[a, b] A_q[a, b] t_ab(r, s),
  // A_p = T dC_p T', t_ab(r, s) = tr(P_a Lambda^r P_b Lambda^s).
  Mat expected = Mat::Zero(np, np);
  Mat A(m, m);
  for (Index p = 0; p < m; ++p)
    for (Index e = 0; e < m; ++e) {
      const Index a = row[e], b = col[e], i = row[p], j = col[p];
      A(e, p) = s.Tr(a, i) * s.Tr(b, j);
      if (i != j) A(e, p) += s.Tr(a, j) * s.Tr(b, i);
    }
  Mat Xs(N, k * J);             // Xs_a Xs_a' = W_a X (X'W_a X)^-1 X'W_a
  Mat rest(N, k);
  for (Index a = 0; a < k; ++a) {
    auto Xa = Xs.middleCols(a * J, J);
    Xa = s.W.col(a).asDiagonal() * D.X;
    s.F11[a].matrixU().solveInPlace<Eigen::OnTheRight>(Xa);
    rest.col(a) = Xa.rowwise().squaredNorm();
  }
  const Mat LXs = D.lambda.asDiagonal() * Xs;
  const Mat C0 = Xs.transpose() * Xs, C1 = Xs.transpose() * LXs;
  Mat ww(N, m), powers(N, 3);   // the diagonal of P_a o P_b, but for C0 and C1
  powers.col(0).setOnes();
  powers.col(1) = D.lambda;
  powers.col(2) = D.lambda.cwiseAbs2();
  for (Index e = 0; e < m; ++e) {
    const Index a = row[e], b = col[e];
    ww.col(e) = s.W.col(a).array() * (s.W.col(b) - rest.col(b)).array() -
                rest.col(a).array() * s.W.col(b).array();
  }
  Mat t = ww.transpose() * powers;
  for (Index e = 0; e < m; ++e) {
    const auto c0 = C0.block(row[e] * J, col[e] * J, J, J);
    const auto c1 = C1.block(row[e] * J, col[e] * J, J, J);
    t(e, 0) += c0.squaredNorm();
    t(e, 1) += c0.cwiseProduct(c1).sum();
    t(e, 2) += c1.squaredNorm();
    if (row[e] == col[e]) t.row(e) *= 0.5;
  }
  const Mat F2 = A.transpose() * t.col(2).asDiagonal() * A;
  const Mat F1 = A.transpose() * t.col(1).asDiagonal() * A;
  const Mat F0 = A.transpose() * t.col(0).asDiagonal() * A;
  expected.topLeftCorner(m, m) = F2;
  expected.bottomLeftCorner(m, m) = F1;
  expected.topRightCorner(m, m) = F1;
  expected.bottomRightCorner(m, m) = F0;
  s.observed = 2.0 * info - expected;
}

struct Fit {
  State at;
  int iterations = 0, evaluations = 0;
  double gain = kInf;
};

// Covariances C_r = L_r L_r', from the lower triangles of all the L_r.
class Factors {
 public:
  explicit Factors(const Reml& reml) : R(reml), m(reml.D.entries()), nc(reml.D.covs()),
                              np(m * nc), k(reml.D.k()) {}

  // the lower triangles of the covariances
  void entries(const Vec& par, Vec& out) const {
    out.resize(np);
    for (Index r = 0; r < nc; ++r) {
      const double* p = par.data() + r * m;
      for (Index a = 0; a < m; ++a) {
        const double* li = p + R.row[a] * (R.row[a] + 1) / 2;
        const double* lj = p + R.col[a] * (R.col[a] + 1) / 2;
        double sum = 0.0;
        for (Index c = 0; c <= R.col[a]; ++c) sum += li[c] * lj[c];
        out[r * m + a] = sum;
      }
    }
  }

  // Gradient and Hessian in the parameters of a function of the entries with
  // gradient `g` and Hessian `H`: J'g, and J'H J plus the curvature of L L'.
  void chain(const Vec& par, const Vec& g, const Mat& H, Vec& gradient,
             Mat& hessian) {
    gradient.resize(np);
    hessian.resize(np, np);
    jac.resize(nc);
    for (Index r = 0; r < nc; ++r) {
      Mat& jr = jac[r];
      jr.setZero(m, m);
      const double* p = par.data() + r * m;
      for (Index a = 0; a < m; ++a) {
        const Index i = R.row[a], j = R.col[a];
        // C_ij = sum_c L_ic L_jc
        for (Index c = 0; c <= j; ++c) {
          jr(a, at(i, c)) += p[at(j, c)];
          jr(a, at(j, c)) += p[at(i, c)];
        }
      }
      gradient.segment(r * m, m).noalias() =
          jr.transpose() * g.segment(r * m, m);
    }
    for (Index r = 0; r < nc; ++r) {
      HJ.noalias() = H.middleCols(r * m, m) * jac[r];
      for (Index q = r; q < nc; ++q)
        hessian.block(q * m, r * m, m, m).noalias() =
            jac[q].transpose() * HJ.middleRows(q * m, m);
      for (Index a = 0; a < m; ++a) {
        const Index i = R.row[a], j = R.col[a];
        const double ga = g[r * m + a];
        for (Index c = 0; c <= j; ++c) {
          const Index x = r * m + at(i, c), y = r * m + at(j, c);
          if (i == j) hessian(x, x) += 2.0 * ga;
          else hessian(x, y) += ga;          // i > j, so x > y: lower triangle
        }
      }
    }
  }

  const Reml& R;
  const Index m, nc, np, k;

 private:
  static Index at(Index i, Index j) { return i * (i + 1) / 2 + j; }
  std::vector<Mat> jac;
  Mat HJ;
};

// Minimises q(C) = g'x + x'H x / 2, x = C - C(par), over positive semi-definite
// C = L L', from `par` and in place. Newton steps on L, damped when the Hessian
// is not positive definite or a step does not lower q. Returns the decrease.
//
// L L' is stationary at a singular L whatever q does off it. So wherever the
// steps end, q is also followed along dd', for d the direction in which its
// gradient is lowest, and the steps go on from there if that is worth `tol`.
// H positive definite makes q convex: the end point is its minimum.
double minimise_model(Factors& f, const Vec& g, const Mat& H, double tol,
                      Vec& par) {
  Vec from, x, next, grad, gx, step, size;
  Mat hess, K;
  f.entries(par, from);
  x.setZero(f.np);
  gx = g;
  double q = 0.0, damp = 0.0;
  Eigen::LLT<Mat> llt(f.np);
  int escapes = 0;
  // takes the most promising such step; false when none is worth it
  auto escape = [&]() {
    if (++escapes > 10) return false;
    double best = tol, length = 0.0;
    Index which = -1;
    Vec along, entry(f.m), direction;
    for (Index r = 0; r < f.nc; ++r) {
      Mat S(f.k, f.k);
      for (Index a = 0; a < f.m; ++a) {
        const Index i = f.R.row[a], j = f.R.col[a];
        S(i, j) = S(j, i) = (i == j ? 1.0 : 0.5) * gx[r * f.m + a];
      }
      Eigen::SelfAdjointEigenSolver<Mat> e(S);
      const double slope = e.eigenvalues()[0];
      if (!(slope < 0.0)) continue;
      along = e.eigenvectors().col(0);
      for (Index a = 0; a < f.m; ++a)
        entry[a] = along[f.R.row[a]] * along[f.R.col[a]];
      const double curve = entry.dot(
          H.block(r * f.m, r * f.m, f.m, f.m).selfadjointView<Lower>() * entry);
      if (!(curve > 0.0) || 0.5 * slope * slope / curve <= best) continue;
      best = 0.5 * slope * slope / curve;
      which = r;
      length = -slope / curve;
      direction = along;
    }
    if (which < 0) return false;
    // the triangular factor of L L' + length dd'
    Mat stacked = Mat::Zero(f.k + 1, f.k);
    for (Index a = 0; a < f.m; ++a)
      stacked(f.R.col[a], f.R.row[a]) = par[which * f.m + a];
    stacked.row(f.k) = std::sqrt(length) * direction.transpose();
    const Mat QR = Eigen::HouseholderQR<Mat>(stacked).matrixQR();
    for (Index a = 0; a < f.m; ++a)
      par[which * f.m + a] = QR(f.R.col[a], f.R.row[a]);
    f.entries(par, x);
    x -= from;
    gx = H.selfadjointView<Lower>() * x;
    q = x.dot(g) + 0.5 * x.dot(gx);
    gx += g;
    damp = 0.0;
    return true;
  };
  for (int iteration = 0; iteration < 100; ++iteration) {
    f.chain(par, gx, H, grad, hess);
    // damped in proportion to the diagonal: the directions of a nearly
    // singular covariance are on a scale of their own
    size = hess.diagonal().cwiseAbs();
    size = size.cwiseMax(1e-12 * size.maxCoeff());
    bool accepted = false;
    for (int attempt = 0; attempt < 30; ++attempt) {
      K = hess;
      K.diagonal() += (1e-12 + damp) * size;
      llt.compute(K);
      if (llt.info() != Eigen::Success) {
        damp = std::max(4.0 * damp, 1e-4);
        continue;
      }
      step = -grad;
      llt.solveInPlace(step);
      const double newton = -0.5 * grad.dot(step);
      // curvature of the undamped model along the step
      const double predicted =
          newton + 0.5 * damp * step.cwiseAbs2().dot(size);
      if (newton < std::max(tol, 1e-3 * -q) && damp <= 1e-3) break;
      next = par + step;
      Vec y;
      f.entries(next, y);
      y -= from;
      Vec Hy = H.selfadjointView<Lower>() * y;
      const double q_next = y.dot(g) + 0.5 * y.dot(Hy);
      const double gained = q - q_next;
      if (gained > 1e-4 * predicted) {
        damp = gained > 0.75 * predicted ? damp / 10.0
               : gained < 0.25 * predicted ? std::max(4.0 * damp, 1e-4)
                                           : damp;
        if (damp < 1e-6) damp = 0.0;
        par.swap(next);
        q = q_next;
        gx = g + Hy;
        accepted = true;
        break;
      }
      damp = std::max(5.0 * damp, 1e-3);
    }
    if (!accepted && !escape()) break;
  }
  return -q;
}

// The likelihood is close to quadratic in the covariances, much less so in
// their Cholesky factors when one of them is nearly singular. So each step
// minimises the quadratic model in the covariances over positive semi-definite
// ones, which costs no pass over the data, and is damped in the metric of the
// average information when the likelihood does not follow. Stops when a step
// would gain less than `gain_tol` log-likelihood units, and leaves in `gain`
// what the last undamped model had to offer.
void optimise(const Reml& reml, const Vec& start, int max_iter, double gain_tol,
              Fit& fit) {
  State here, next;
  fit.iterations = 0;
  if (!reml.value(start, here)) {
    fit.at = std::move(here);
    return;
  }
  ++fit.evaluations;
  Factors factors(reml);
  const Index np = start.size();
  const bool secant = reml.D.u() > 0;
  Mat correction = Mat::Zero(np, np);   // what the average information misses
  double damp = 0.0;
  Vec par, change, before;
  Mat H;
  Eigen::LLT<Mat> llt;
  reml.gradient(here);
  reml.curvature(here);
  while (true) {
    // far from the optimum the observed information can be indefinite; the
    // average information is not
    H = here.observed;
    if (secant) H += correction;
    llt.compute(H);
    if (llt.info() != Eigen::Success) H = here.information;
    H.diagonal() += 1e-10 * here.information.diagonal();
    bool accepted = false;
    for (int attempt = 0; attempt < 30; ++attempt) {
      par = here.par;
      const double predicted = minimise_model(
          factors, here.entry_gradient,
          damp > 0.0 ? Mat(H + damp * here.information) : H, 0.1 * gain_tol, par);
      if (damp == 0.0) fit.gain = predicted;
      if (predicted < gain_tol || fit.iterations >= max_iter) break;
      const bool ok = reml.value(par, next);
      ++fit.evaluations;
      const double gained = here.value - next.value;
      if (ok && gained > 1e-3 * predicted) {
        if (gained > 0.5 * predicted) damp = damp < 0.1 ? 0.0 : damp / 10.0;
        else if (gained < 0.2 * predicted) damp = std::max(4.0 * damp, 0.5);
        accepted = true;
        break;
      }
      damp = std::max(5.0 * damp, 1.0);
    }
    if (!accepted) {
      if (fit.gain < gain_tol || fit.iterations >= max_iter ||
          correction.isZero(0.0))
        break;
      // the secant corrections may be what misleads: start them again
      correction.setZero();
      damp = 0.0;
      continue;
    }
    fit.gain = kInf;
    ++fit.iterations;
    reml.gradient(next);
    reml.curvature(next);
    if (secant) {
      // symmetric rank-one update
      factors.entries(here.par, before);
      factors.entries(next.par, change);
      change -= before;
      const Vec miss = next.entry_gradient - here.entry_gradient -
                       (next.information + correction) * change;
      const double curve = miss.dot(change);
      if (std::fabs(curve) > 1e-6 * miss.norm() * change.norm())
        correction.noalias() += miss * miss.transpose() / curve;
    }
    std::swap(here, next);
  }
  if (!(fit.gain < 1e-6)) {
    // judged by the average information, as the last resort
    H = here.information;
    H.diagonal() *= 1.0 + 1e-10;
    par = here.par;
    fit.gain = minimise_model(factors, here.entry_gradient, H, 0.1 * gain_tol,
                              par);
  }
  fit.at = std::move(here);
}

// The lower triangles of the Cholesky factors of the covariances, in order.
bool parameters(const Reml& reml, const std::vector<Mat>& covs, Vec& par) {
  const Index m = reml.D.entries();
  par.resize(static_cast<Index>(covs.size()) * m);
  for (size_t r = 0; r < covs.size(); ++r) {
    Mat C = covs[r];
    if (r + 1 < covs.size()) C.diagonal().array() += 1e-10;
    Eigen::LLT<Mat> llt(C);
    if (llt.info() != Eigen::Success) return false;
    const Mat L = llt.matrixL();
    for (Index a = 0; a < m; ++a) par[r * m + a] = L(reml.row[a], reml.col[a]);
  }
  return true;
}

// Starting covariances from moment estimates, which can be indefinite: each is
// given at least `least` of the phenotypic (co)variance `P` in every
// direction. Those the caller supplied are taken as they are.
void tame(std::vector<Mat>& covs, const std::vector<bool>& given, Mat P,
          double least) {
  Eigen::SelfAdjointEigenSolver<Mat> e(P);
  const Vec root = e.eigenvalues().cwiseMax(1e-3 * e.eigenvalues().maxCoeff())
                       .cwiseSqrt();
  const Mat half = e.eigenvectors() * root.asDiagonal();
  const Mat half_inv = root.cwiseInverse().asDiagonal() *
                       e.eigenvectors().transpose();
  for (size_t r = 0; r < covs.size(); ++r) {
    if (given[r]) continue;
    Eigen::SelfAdjointEigenSolver<Mat> c(
        Mat(half_inv * covs[r] * half_inv.transpose()));
    const Mat V = half * c.eigenvectors();
    covs[r] = V * c.eigenvalues().cwiseMax(least).cwiseMin(1.0).asDiagonal() *
              V.transpose();
  }
}

// ---- R interface ----------------------------------------------------------

SEXP element(SEXP list, const char* name) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    if (!std::strcmp(CHAR(STRING_ELT(names, i)), name)) return VECTOR_ELT(list, i);
  return R_NilValue;
}

Eigen::Map<const Mat> matrix(SEXP x) {
  return Eigen::Map<const Mat>(REAL(x), Rf_nrows(x), Rf_ncols(x));
}

SEXP wrap(const Mat& M) {
  SEXP out = Rf_allocMatrix(REALSXP, static_cast<int>(M.rows()),
                            static_cast<int>(M.cols()));
  std::copy(M.data(), M.data() + M.size(), REAL(out));
  return out;
}

SEXP wrap(const std::vector<Mat>& Ms) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(Ms.size())));
  for (size_t i = 0; i < Ms.size(); ++i)
    SET_VECTOR_ELT(out, static_cast<R_xlen_t>(i), wrap(Ms[i]));
  UNPROTECT(1);
  return out;
}

Data read_data(SEXP list) {
  Data D;
  D.Y = matrix(element(list, "Y"));
  D.X = matrix(element(list, "X"));
  D.V = matrix(element(list, "V"));
  SEXP lambda = element(list, "lambda");
  D.lambda = Eigen::Map<const Vec>(REAL(lambda), Rf_xlength(lambda));
  D.floor = Rf_asReal(element(list, "floor"));
  SEXP gap_vector = element(list, "gap_vector");
  SEXP gap_trait = element(list, "gap_trait");
  for (R_xlen_t i = 0; i < Rf_xlength(gap_trait); ++i) {
    D.gap_trait.push_back(INTEGER(gap_trait)[i] - 1);
    D.vector_of.push_back(INTEGER(gap_vector)[i] - 1);
  }
  SEXP levels = element(list, "levels");
  Index at = D.V.cols();
  for (R_xlen_t r = 0; r < Rf_xlength(levels); ++r) at -= INTEGER(levels)[r];
  for (R_xlen_t r = 0; r < Rf_xlength(levels); ++r) {
    Term term{at, INTEGER(levels)[r], static_cast<Index>(D.vector_of.size())};
    for (Index t = 0; t < D.k(); ++t)
      for (Index l = 0; l < term.levels; ++l)
        D.vector_of.push_back(static_cast<int>(at + l));
    at += term.levels;
    D.terms.push_back(term);
  }
  return D;
}

std::vector<Mat> read_covs(SEXP list) {
  std::vector<Mat> out;
  for (R_xlen_t r = 0; r < Rf_xlength(list); ++r)
    out.push_back(matrix(VECTOR_ELT(list, r)));
  return out;
}

// C++ exceptions must not cross into R, nor R errors skip C++ destructors:
// `body` returns an unprotected SEXP or throws.
template <typename Body>
SEXP guarded(Body body) {
  char message[256] = "";
  SEXP out = R_NilValue;
  try {
    out = body();
  } catch (const std::exception& e) {
    std::strncpy(message, e.what(), sizeof(message) - 1);
  } catch (...) {
    std::strncpy(message, "unknown C++ error", sizeof(message) - 1);
  }
  if (message[0]) Rf_error("reml engine: %s", message);
  return out;
}

SEXP named_list(const std::vector<const char*>& names) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(names.size())));
  SEXP labels = PROTECT(Rf_allocVector(STRSXP, Rf_xlength(out)));
  for (size_t i = 0; i < names.size(); ++i)
    SET_STRING_ELT(labels, static_cast<R_xlen_t>(i), Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, labels);
  UNPROTECT(2);
  return out;
}

}  // namespace

// Fits a block from the starting covariances (G, the random terms, E).
extern "C" SEXP indri_reml_fit(SEXP data, SEXP start, SEXP given,
                               SEXP residual, SEXP max_iter, SEXP gain_tol) {
  return guarded([&]() -> SEXP {
    const Data D = read_data(data);
    const Reml reml(D);
    const int iterations = Rf_asInteger(max_iter);
    const double tol = Rf_asReal(gain_tol);
    Vec par;
    std::vector<Mat> covs = read_covs(start);
    std::vector<bool> fixed(LOGICAL(given), LOGICAL(given) + covs.size());
    tame(covs, fixed, matrix(residual), 0.05);
    if (!parameters(reml, covs, par))
      throw std::runtime_error("a starting covariance is not positive definite");
    Fit fit;
    optimise(reml, par, iterations, tol, fit);
    if (!std::isfinite(fit.at.value))
      throw std::runtime_error(
          "the likelihood cannot be evaluated at the starting values");
    // inverse average information of G's entries, NULL when singular
    const Index m = D.entries();
    Mat vcov;
    Eigen::LLT<Mat> information(fit.at.information);
    if (information.info() == Eigen::Success) {
      vcov = information.solve(Mat::Identity(m * D.covs(), m)).topRows(m);
      vcov = Mat(0.5 * (vcov + vcov.transpose()));
      if (!vcov.allFinite()) vcov.resize(0, 0);
    }
    SEXP out = PROTECT(named_list({"cov", "vcov", "value", "gain",
                                   "converged", "iterations", "evaluations"}));
    SET_VECTOR_ELT(out, 0, wrap(fit.at.cov));
    if (vcov.size()) SET_VECTOR_ELT(out, 1, wrap(vcov));
    SET_VECTOR_ELT(out, 2, Rf_ScalarReal(fit.at.value));
    SET_VECTOR_ELT(out, 3, Rf_ScalarReal(fit.gain));
    SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(fit.gain < 1e-6));
    SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(fit.iterations));
    SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(fit.evaluations));
    UNPROTECT(1);
    return out;
  });
}

// Everything the optimiser uses at one parameter vector, for the tests.
extern "C" SEXP indri_reml_at(SEXP data, SEXP par) {
  return guarded([&]() -> SEXP {
    const Data D = read_data(data);
    const Reml reml(D);
    State s;
    if (!reml.value(Eigen::Map<const Vec>(REAL(par), Rf_xlength(par)), s))
      throw std::runtime_error("the likelihood cannot be evaluated here");
    reml.gradient(s);
    reml.curvature(s);
    SEXP out = PROTECT(named_list({"value", "gradient", "cov", "score",
                                   "information", "observed"}));
    SET_VECTOR_ELT(out, 0, Rf_ScalarReal(s.value));
    SEXP g = Rf_allocVector(REALSXP, s.gradient.size());
    SET_VECTOR_ELT(out, 1, g);
    std::copy(s.gradient.data(), s.gradient.data() + s.gradient.size(), REAL(g));
    SET_VECTOR_ELT(out, 2, wrap(s.cov));
    SET_VECTOR_ELT(out, 3, wrap(s.score));
    SET_VECTOR_ELT(out, 4, wrap(s.information));
    SET_VECTOR_ELT(out, 5, wrap(s.observed));
    UNPROTECT(1);
    return out;
  });
}
