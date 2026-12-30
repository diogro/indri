// The test of one window in the variance-component scan, indri_gwas_local().
// See R/gwas-local.R for the model.
//
// For the whitened trait c the window adds w_c L L' to a covariance whose
// inverse is known, w_c = tau d_c. With M = L' V0^-1 L,
//   a' V^-1 b = a' V0^-1 b - w u_a' (I + w M)^-1 u_b,   u_a = L' V0^-1 a,
//   log |V|   = log |V0| + log |I + w M|.
// M is reduced once to tridiagonal form, M = Q T Q'. The criterion at any tau
// then takes one pass down the tridiagonal I + w T, and no eigenvectors.

#include "indri.h"
#include "scan_random.h"

#include <R_ext/Applic.h>
#include <Rmath.h>

namespace {

using namespace indri;

// The singular values and right singular vectors. Eigen 5 takes the options of
// the decomposition in its type, and Eigen 3.4 in the constructor.
#if EIGEN_VERSION_AT_LEAST(3, 4, 90)
using ThinV = Eigen::BDCSVD<Mat, Eigen::ComputeThinV>;
ThinV thin_v(const Mat& M) { return ThinV(M); }
#else
using ThinV = Eigen::BDCSVD<Mat>;
ThinV thin_v(const Mat& M) { return ThinV(M, Eigen::ComputeThinV); }
#endif

// One independent part of the covariance (a whitened trait, or all of them
// when random terms couple them) with what the criterion needs under V0.
struct Piece {
  double d;
  double logdet;          // log |V0|
  double yy;
  Vec Xy;
  Mat XX;
  Mat M;
  Vec Ly;                 // L' V0^-1 y
  Mat LX;                 // L' V0^-1 X
  Vec diagonal, below;    // T, with Ly and LX turned to Q'Ly and Q'LX

  void tridiagonalise() {
    const Index r = M.rows();
    if (r < 3) {
      diagonal = M.diagonal();
      below = r == 2 ? Vec::Constant(1, M(1, 0)) : Vec();
      return;
    }
    const Eigen::Tridiagonalization<Mat> t(M);
    diagonal = t.diagonal();
    below = t.subDiagonal();
    const auto Qt = t.matrixQ().adjoint();
    Ly = Mat(Qt * Ly);
    LX = Mat(Qt * LX);
  }
};

// Adds the piece's part of the REML criterion, given the terms of the window:
// log |I + w M| and w u' (I + w M)^-1 u.
void close(const Piece& p, double logdet, double yy, const Vec& Xy,
           const Mat& XX, double& q, double& ld) {
  const Eigen::LLT<Mat> R(p.XX - XX);
  if (R.info() != Eigen::Success) {
    q = kInf;
    return;
  }
  const Vec z = R.matrixL().solve(Vec(p.Xy - Xy));
  q += p.yy - yy - z.squaredNorm();
  ld += p.logdet + logdet +
        2.0 * Mat(R.matrixL()).diagonal().array().log().sum();
}

double criterion(const std::vector<Piece>& pieces, double tau, double n) {
  double q = 0.0, ld = 0.0;
  for (const Piece& p : pieces) {
    const double w = tau * p.d;
    const Index r = p.diagonal.size(), J = p.Xy.size();
    double logdet = 0.0, yy = 0.0;
    Vec Xy = Vec::Zero(J);
    Mat XX = Mat::Zero(J, J);
    if (w > 0.0) {
      // I + w T = L diag(s) L', and z = L^-1 u row by row
      double s = 0.0, zy = 0.0;
      Vec zx = Vec::Zero(J);
      for (Index i = 0; i < r; ++i) {
        const double off = i ? w * p.below(i - 1) : 0.0;
        const double f = i ? off / s : 0.0;
        s = 1.0 + w * p.diagonal(i) - f * off;
        zy = p.Ly(i) - f * zy;
        zx = p.LX.row(i).transpose() - f * zx;
        logdet += std::log(s);
        const double g = w / s;
        yy += g * zy * zy;
        Xy += g * zy * zx;
        XX += g * zx * zx.transpose();
      }
    }
    close(p, logdet, yy, Xy, XX, q, ld);
  }
  return 0.5 * (ld + n * std::log(q / n));
}

struct Group {
  Mat y;
  Vec d;
  double delta, n;
  const Background* random;
};

// The pieces of independent traits at the ratio `delta`, polygenic variances
// d; the window's variance is left at w = tau d_c.
std::vector<Piece> pieces_of(const Mat& L, const Mat& y, const Mat& X,
                             const MapVec& lambda, const Vec& d, double delta) {
  std::vector<Piece> out(static_cast<size_t>(d.size()));
  for (Index c = 0; c < d.size(); ++c) {
    Piece& p = out[static_cast<size_t>(c)];
    const Arr v = lambda.array() * d(c) + delta;
    const Vec w = v.inverse().matrix();
    const Vec root = w.cwiseSqrt();
    const Mat LD = root.asDiagonal() * L, XD = root.asDiagonal() * X;
    const Vec yD = root.cwiseProduct(y.col(c));
    p.d = d(c);
    p.logdet = v.log().sum();
    p.yy = yD.squaredNorm();
    p.Xy = XD.transpose() * yD;
    p.XX = XD.transpose() * XD;
    p.M = Mat::Zero(L.cols(), L.cols());
    p.M.selfadjointView<Lower>().rankUpdate(LD.transpose());
    p.M.triangularView<Eigen::StrictlyUpper>() = p.M.transpose();
    p.Ly = LD.transpose() * yD;
    p.LX = LD.transpose() * XD;
  }
  return out;
}

// With random terms the traits are coupled, and the window's loadings are
// +_c sqrt(d_c) L: one piece, with the null covariance of scan_random.h.
std::vector<Piece> pieces_of(const Mat& L, const Background& V) {
  const Index r = L.cols(), J = V.J(), l = V.l();
  std::vector<Index> traits;
  for (Index c = 0; c < V.P(); ++c)
    if (V.d(c) > 0.0) traits.push_back(c);
  const Index P = static_cast<Index>(traits.size());
  std::vector<Piece> out(1);
  Piece& p = out[0];
  p.d = 1.0;
  p.logdet = V.logdet;
  p.yy = V.yy;
  p.Xy = V.Xy;
  p.XX = V.XX;
  p.M.resize(P * r, P * r);
  p.Ly.resize(P * r);
  p.LX.resize(P * r, V.P() * J);
  std::vector<Mat> h(static_cast<size_t>(P));
  for (Index a = 0; a < P; ++a) {
    const Index c = traits[static_cast<size_t>(a)];
    const double root = std::sqrt(V.d(c));
    const Mat LD = root * (V.Dinv.col(c).asDiagonal() * L);
    h[static_cast<size_t>(a)] = V.Z.transpose() * LD;
    const Mat& ha = h[static_cast<size_t>(a)];
    p.Ly.segment(a * r, r) = LD.transpose() * V.y.col(c) -
                             ha.transpose() * V.By.segment(c * l, l);
    p.LX.middleRows(a * r, r) = -(ha.transpose() * V.BX.middleRows(c * l, l));
    p.LX.block(a * r, c * J, r, J) += LD.transpose() * V.X;
    for (Index b = 0; b <= a; ++b) {
      const Index e = traits[static_cast<size_t>(b)];
      Mat block = -(ha.transpose() * V.B.block(c * l, e * l, l, l) *
                    h[static_cast<size_t>(b)]);
      if (a == b) block += root * (LD.transpose() * L);
      p.M.block(a * r, b * r, r, r) = block;
      if (a != b) p.M.block(b * r, a * r, r, r) = block.transpose();
    }
  }
  p.M = Mat(0.5 * (p.M + p.M.transpose()));
  return out;
}

// The score statistic of tau = 0 and the weights of its chi-squares.
void score(const std::vector<Piece>& pieces, double n, double& stat, Vec& nu) {
  double q0 = 0.0, u2 = 0.0;
  std::vector<double> weights;
  for (const Piece& p : pieces) {
    const Eigen::LLT<Mat> R(p.XX);
    const Vec beta = R.solve(p.Xy);
    q0 += p.yy - p.Xy.dot(beta);
    if (!(p.d > 0.0)) continue;
    u2 += p.d * (p.Ly - p.LX * beta).squaredNorm();
    const Mat LPL = p.M - p.LX * R.solve(Mat(p.LX.transpose()));
    const Eigen::SelfAdjointEigenSolver<Mat> e(
        Mat(0.5 * (LPL + LPL.transpose())), Eigen::EigenvaluesOnly);
    for (Index i = 0; i < LPL.rows(); ++i)
      weights.push_back(p.d * e.eigenvalues()(i));
  }
  stat = u2 / (q0 / n);
  nu = Eigen::Map<const Vec>(weights.data(), static_cast<Index>(weights.size()));
}

// background = "refit": the criterion in the logs of a = 1 / delta and of the
// window variance relative to the residual one. M changes with a, so each
// evaluation takes a Cholesky factor of I + w M.
struct Refit {
  const Mat& L;
  const Group& g;
  const Mat& X;
  const MapVec& lambda;
  double largest;

  double at(double a, double k) const {
    double q = 0.0, ld = 0.0;
    const std::vector<Piece> pieces =
        pieces_of(L, g.y, X, lambda, Vec(g.d * a), 1.0);
    for (Index c = 0; c < g.d.size(); ++c) {
      const Piece& p = pieces[static_cast<size_t>(c)];
      const double w = k * g.d(c) / largest;
      Mat A = w * p.M;
      A.diagonal().array() += 1.0;
      const Eigen::LLT<Mat> R(A);
      if (R.info() != Eigen::Success) return kInf;
      const Vec zy = R.matrixL().solve(p.Ly);
      const Mat zx = R.matrixL().solve(p.LX);
      close(p, 2.0 * Mat(R.matrixL()).diagonal().array().log().sum(),
            w * zy.squaredNorm(), w * (zx.transpose() * zy),
            w * (zx.transpose() * zx), q, ld);
    }
    return 0.5 * (ld + g.n * std::log(q / g.n));
  }

  // for nmmin(), which is C: nothing may be thrown through it
  static double evaluate(int, double* par, void* self) noexcept {
    try {
      const double y = static_cast<const Refit*>(self)->at(std::exp(par[0]),
                                                           std::exp(par[1]));
      return std::isfinite(y) ? y : 1e35;
    } catch (...) {
      return 1e35;
    }
  }
};

}  // namespace

// Tests one window with rotated loadings L against each group of traits.
// Returns the rank of the window (0 when X leaves nothing of it) and, per
// group, stat, p, tau and delta; for the score test, `nu` instead of p.
extern "C" SEXP indri_local_test(SEXP L_, SEXP X_, SEXP lambda_, SEXP groups_,
                                 SEXP score_, SEXP refit_) {
  return guarded("window test", [&]() -> SEXP {
    const Mat X = matrix(X_);
    const MapVec lambda = vector(lambda_);
    const bool by_score = Rf_asLogical(score_), refit = Rf_asLogical(refit_);
    const Mat XX_inv_Xt = left_inverse(X);
    const Index G = Rf_xlength(groups_);

    // Centre the loadings on X (REML does not see the part in the span of X),
    // reduce them to their rank and scale L L' to a mean diagonal of one.
    Mat L = matrix(L_);
    const Index N = L.rows();
    const double before = L.squaredNorm();
    project_off(X, XX_inv_Xt, L);
    Index rank = 0;
    if (L.squaredNorm() > 1e-24 * before) {
      Mat R = L;
      if (L.cols() < N)
        R = Mat(Eigen::HouseholderQR<Mat>(L).matrixQR().topRows(L.cols())
                    .triangularView<Upper>());
      const ThinV svd = thin_v(R);
      const Vec& s = svd.singularValues();
      while (rank < s.size() && s(rank) > 1e-8 * s(0)) ++rank;
      L = Mat(L * svd.matrixV().leftCols(rank));
      L /= std::sqrt(L.squaredNorm() / static_cast<double>(N));
    }

    Vec stat = Vec::Constant(G, NA_REAL), p = stat, tau = stat, delta = stat;
    SEXP out = PROTECT(named_list({"rank", "stat", "p", "tau", "delta", "nu"}));
    SEXP nu_ = Rf_allocVector(VECSXP, by_score ? G : 0);
    SET_VECTOR_ELT(out, 5, nu_);
    for (Index i = 0; rank && i < G; ++i) {
      SEXP group = VECTOR_ELT(groups_, i);
      SEXP random = element(group, "random");
      Group g;
      g.random = random == R_NilValue
          ? nullptr
          : static_cast<const Background*>(R_ExternalPtrAddr(random));
      if (random != R_NilValue && !g.random)
        throw std::runtime_error("the null model is gone");
      g.d = vector(element(group, "d"));
      g.delta = Rf_asReal(element(group, "delta"));
      g.n = Rf_asReal(element(group, "n"));
      if (!g.random) {
        g.y = matrix(element(group, "Ys"));
        project_off(X, XX_inv_Xt, g.y);
      }
      std::vector<Piece> pieces =
          g.random ? pieces_of(L, *g.random)
                   : pieces_of(L, g.y, X, lambda, g.d, g.delta);
      delta(i) = g.delta;
      if (by_score) {
        Vec nu;
        score(pieces, g.n, stat(i), nu);
        SET_VECTOR_ELT(nu_, i, wrap(nu));
        continue;
      }
      // tau = k delta / max(d): k is the largest window variance relative to
      // the residual one, which stays bounded when the polygenic variance is
      // small (and tau, relative to it, does not).
      const double largest = g.d.maxCoeff();
      if (!(largest > 0.0)) continue;
      for (Piece& piece : pieces) piece.tridiagonalise();
      const double null = criterion(pieces, 0.0, g.n);
      const double unit = g.delta / largest;
      const double k = minimise(-15.0, 6.0, 1e-8, [&](double x) {
        return criterion(pieces, std::exp(x) * unit, g.n);
      });
      tau(i) = std::exp(k) * unit;
      double best = criterion(pieces, tau(i), g.n);
      if (refit) {
        Refit f{L, g, X, lambda, largest};
        double start[2] = {-std::log(g.delta),
                           std::log(std::max(tau(i) / unit, 1e-3))};
        double end[2], value;
        int fail, evaluations;
        if (Refit::evaluate(2, start, &f) < 1e35) {
          nmmin(2, start, end, &value, Refit::evaluate, &fail, R_NegInf, 1e-12,
                &f, 1.0, 0.5, 2.0, 0, &evaluations, 1000);
          if (value < best) {
            best = value;
            delta(i) = std::exp(-end[0]);
            tau(i) = std::exp(end[1]) * delta(i) / largest;
          }
        }
      }
      if (best >= null) {
        best = null;
        tau(i) = 0.0;
        delta(i) = g.delta;
      }
      stat(i) = 2.0 * (null - best);
      p(i) = stat(i) <= 0.0 ? 1.0 : 0.5 * Rf_pchisq(stat(i), 1.0, 0, 0);
    }
    SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(static_cast<int>(rank)));
    SET_VECTOR_ELT(out, 1, wrap(stat));
    SET_VECTOR_ELT(out, 2, wrap(p));
    SET_VECTOR_ELT(out, 3, wrap(tau));
    SET_VECTOR_ELT(out, 4, wrap(delta));
    UNPROTECT(1);
    return out;
  });
}
