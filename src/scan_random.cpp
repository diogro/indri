// Scans with extra random effects: the null fit, REML for the variance ratio
// and the test of each marker's terms. The algebra is in scan_random.h, the
// model in R/gwas-random.R.

#include "scan_random.h"

#include "indri.h"

namespace indri {

Background::Background(SEXP Y_, SEXP X_, SEXP lambda_, SEXP d_, SEXP Z_,
                       SEXP loadings, int threads)
    : y(matrix(Y_)),
      X(matrix(X_)),
      lambda(vector(lambda_)),
      d(vector(d_)),
      threads_(threads) {
  // the residuals of the GLS do not change when a combination of X is taken
  // off y, and the sums of squares then lose no digits to the means
  b0 = left_inverse(X) * y;
  y.noalias() -= X * b0;
  const std::vector<MapMat> Zs = matrices(Z_), Ls = matrices(loadings);
  Index at = 0;
  for (const MapMat& Zr : Zs) at += Zr.cols();
  Z.resize(y.rows(), at);
  at = 0;
  for (size_t r = 0; r < Zs.size(); ++r) {
    first_.push_back(at);
    levels_.push_back(Zs[r].cols());
    Z.middleCols(at, Zs[r].cols()) = Zs[r];
    at += Zs[r].cols();
    // a covariance of lower rank has columns of zeros
    std::vector<Index> keep;
    for (Index a = 0; a < Ls[r].cols(); ++a)
      if (Ls[r].col(a).cwiseAbs().maxCoeff() > 0.0) keep.push_back(a);
    Mat L(Ls[r].rows(), static_cast<Index>(keep.size()));
    for (size_t a = 0; a < keep.size(); ++a) L.col(a) = Ls[r].col(keep[a]);
    loadings_.push_back(L);
    w_ += L.cols() * Zs[r].cols();
  }
}

Mat Background::lift(Index c, const Mat& H) const {
  Mat out(w_, H.cols());
  Index at = 0;
  for (size_t r = 0; r < loadings_.size(); ++r)
    for (Index a = 0; a < loadings_[r].cols(); ++a) {
      out.middleRows(at, levels_[r]) =
          loadings_[r](c, a) * H.middleRows(first_[r], levels_[r]);
      at += levels_[r];
    }
  return out;
}

double Background::fit(double ratio, bool full) {
  delta = ratio;
  const Index p = P(), j = J(), n = N();
  Mat D = lambda * d.transpose();
  D.array() += delta;
  Dinv = D.cwiseInverse();
  logdet = D.array().log().sum();

  std::vector<Mat> H(p), HX(p);
  std::vector<Vec> hy(p);
  XX = Mat::Zero(p * j, p * j);
  Xy.resize(p * j);
  parallel_for(p, threads_, [&](Index c) {
    const Mat ZD = Dinv.col(c).asDiagonal() * Z;
    if (w_) H[c].noalias() = Z.transpose() * ZD;
    HX[c].noalias() = ZD.transpose() * X;
    hy[c].noalias() = ZD.transpose() * y.col(c);
    const Mat XD = Dinv.col(c).asDiagonal() * X;
    XX.block(c * j, c * j, j, j).noalias() = X.transpose() * XD;
    Xy.segment(c * j, j).noalias() = XD.transpose() * y.col(c);
  });
  yy = (y.array().square() * Dinv.array()).sum();

  if (w_) {
    // S = I + sum_c lift(c, lift(c, H_c)'), block by block of the lower half
    struct Block { size_t r, s; Index a, b, row, col; };
    std::vector<Block> blocks;
    Index row = 0;
    for (size_t r = 0; r < loadings_.size(); ++r)
      for (Index a = 0; a < loadings_[r].cols(); ++a) {
        Index col = 0;
        for (size_t s = 0; s <= r; ++s)
          for (Index b = 0; b < loadings_[s].cols(); ++b) {
            if (col <= row) blocks.push_back({r, s, a, b, row, col});
            col += levels_[s];
          }
        row += levels_[r];
      }
    Mat S = Mat::Identity(w_, w_);
    parallel_for(static_cast<Index>(blocks.size()), threads_, [&](Index i) {
      const Block& k = blocks[i];
      auto out = S.block(k.row, k.col, levels_[k.r], levels_[k.s]);
      for (Index c = 0; c < p; ++c)
        out += loadings_[k.r](c, k.a) * loadings_[k.s](c, k.b) *
               H[c].block(first_[k.r], first_[k.s], levels_[k.r], levels_[k.s]);
    });
    const Eigen::LLT<Eigen::Ref<Mat>> chol(S);
    if (chol.info() != Eigen::Success)
      throw std::runtime_error("the covariance of the random terms is singular");
    const auto L = S.triangularView<Lower>();
    logdet += 2.0 * S.diagonal().array().log().sum();
    Mat OX(w_, p * j);
    Vec oy = Vec::Zero(w_);
    for (Index c = 0; c < p; ++c) {
      OX.middleCols(c * j, j) = lift(c, HX[c]);
      oy += lift(c, hy[c]).col(0);
    }
    L.solveInPlace(OX);
    L.solveInPlace(oy);
    XX.noalias() -= OX.transpose() * OX;
    Xy.noalias() -= OX.transpose() * oy;
    yy -= oy.squaredNorm();
    if (full) {
      const Index k = l();
      Mat O(w_, p * k);
      parallel_for(p, threads_, [&](Index c) {
        Mat block = lift(c, Mat::Identity(k, k));
        L.solveInPlace(block);
        O.middleCols(c * k, k) = block;
      });
      B.resize(p * k, p * k);
      parallel_for(p, threads_, [&](Index c) {
        B.middleCols(c * k, k).noalias() = O.transpose() * O.middleCols(c * k, k);
      });
      BX.resize(p * k, p * j);
      By = Vec::Zero(p * k);
      for (Index c = 0; c < p; ++c) {
        BX.middleCols(c * j, j).noalias() = B.middleCols(c * k, k) * HX[c];
        By.noalias() += B.middleCols(c * k, k) * hy[c];
      }
    }
  } else if (full) {
    B = Mat::Zero(p * l(), p * l());
    BX = Mat::Zero(p * l(), p * j);
    By = Vec::Zero(p * l());
  }

  const Eigen::LLT<Mat> R(XX);
  if (R.info() != Eigen::Success)
    throw std::runtime_error("the fixed effects are collinear");
  beta = R.solve(Xy);
  q0 = yy - Xy.dot(beta);
  if (full) XX_inv = R.solve(Mat::Identity(p * j, p * j));
  const double df = static_cast<double>(p * (n - j));
  return 0.5 * (logdet + 2.0 * Mat(R.matrixL()).diagonal().array().log().sum() +
                df * std::log(q0 / df));
}

}  // namespace indri

using namespace indri;

// The variance ratio delta by REML.
extern "C" SEXP indri_random_delta(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP Z,
                                   SEXP loadings, SEXP threads) {
  return guarded("REML for delta", [&]() -> SEXP {
    Background V(Y, X, lambda, d, Z, loadings, Rf_asInteger(threads));
    return Rf_ScalarReal(std::exp(minimise(-12.0, 12.0, 1e-9, [&](double x) {
      return V.fit(std::exp(x), false);
    })));
  });
}

// The null fit at one delta, for indri_gls(): the coefficients of X (stacked
// by trait), their covariance up to sigma^2, the residual sum of squares and
// the REML criterion.
extern "C" SEXP indri_random_null(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP Z,
                                  SEXP loadings, SEXP delta, SEXP threads) {
  return guarded("GLS", [&]() -> SEXP {
    Background V(Y, X, lambda, d, Z, loadings, Rf_asInteger(threads));
    const double reml = V.fit(Rf_asReal(delta), false);
    const Index n = V.P() * V.J();
    const Vec beta =
        V.beta + Eigen::Map<const Vec>(V.b0.data(), V.b0.size());
    SEXP out = PROTECT(named_list({"beta", "XXinv", "q0", "reml"}));
    SET_VECTOR_ELT(out, 0, wrap(beta));
    SET_VECTOR_ELT(out, 1, wrap(Mat(V.XX.llt().solve(Mat::Identity(n, n)))));
    SET_VECTOR_ELT(out, 2, Rf_ScalarReal(V.q0));
    SET_VECTOR_ELT(out, 3, Rf_ScalarReal(reml));
    UNPROTECT(1);
    return out;
  });
}

namespace {

void release(SEXP pointer) {
  delete static_cast<Background*>(R_ExternalPtrAddr(pointer));
  R_ClearExternalPtr(pointer);
}

}  // namespace

// The null fit at one delta, kept in C++ for the scan of the markers.
extern "C" SEXP indri_random_background(SEXP Y, SEXP X, SEXP lambda, SEXP d,
                                        SEXP Z, SEXP loadings, SEXP delta,
                                        SEXP threads) {
  return guarded("null model", [&]() -> SEXP {
    Background* V = new Background(Y, X, lambda, d, Z, loadings,
                                   Rf_asInteger(threads));
    try {
      V->fit(Rf_asReal(delta), true);
    } catch (...) {
      delete V;
      throw;
    }
    SEXP out = PROTECT(R_MakeExternalPtr(V, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(out, release, TRUE);
    UNPROTECT(1);
    return out;
  });
}

// One chunk of markers with K rotated terms each: the likelihood-ratio
// statistic of the terms in every trait (NA where they are not estimable), and
// their coefficients, term x trait x marker, on the whitened traits. `without` is
// a list of sets of terms: `reduced` has the statistic of the model that lacks
// each set, so that the difference tests the set given the other terms.
extern "C" SEXP indri_random_scan(SEXP background, SEXP terms_, SEXP skip_,
                                  SEXP without_, SEXP threads_) {
  return guarded("scan", [&]() -> SEXP {
    const Background* pointer =
        static_cast<const Background*>(R_ExternalPtrAddr(background));
    if (!pointer) throw std::runtime_error("the null model is gone");
    const Background& V = *pointer;
    const std::vector<MapMat> T = matrices(terms_);
    const int* skip = LOGICAL(skip_);
    const int threads = Rf_asInteger(threads_);
    const Index K = static_cast<Index>(T.size()), M = T[0].cols();
    const Index P = V.P(), J = V.J(), l = V.l(), q = P * K;
    const Mat XX_inv_Xt = left_inverse(V.X);

    // the rows of S that stay in each reduced model
    const Index sets = Rf_xlength(without_);
    std::vector<std::vector<Index>> stay(sets);
    for (Index s = 0; s < sets; ++s) {
      SEXP set = VECTOR_ELT(without_, s);
      std::vector<bool> drop(K, false);
      for (R_xlen_t k = 0; k < Rf_xlength(set); ++k) drop[INTEGER(set)[k] - 1] = true;
      for (Index a = 0; a < q; ++a)
        if (!drop[a % K]) stay[s].push_back(a);
    }

    SEXP out = PROTECT(named_list({"stat", "beta", "reduced"}));
    SEXP stat_ = Rf_allocVector(REALSXP, M);
    SET_VECTOR_ELT(out, 0, stat_);
    SEXP beta_ = Rf_allocMatrix(REALSXP, static_cast<int>(q), static_cast<int>(M));
    SET_VECTOR_ELT(out, 1, beta_);
    SEXP reduced_ = Rf_allocMatrix(REALSXP, static_cast<int>(M), static_cast<int>(sets));
    SET_VECTOR_ELT(out, 2, reduced_);
    double* stat = REAL(stat_);
    double* beta = REAL(beta_);
    double* reduced = REAL(reduced_);
    std::fill(reduced, reduced + M * sets, NA_REAL);
    std::fill(stat, stat + M, NA_REAL);
    std::fill(beta, beta + q * M, NA_REAL);

    const Index size = 32;
    parallel_for((M + size - 1) / size, threads, [&](Index task) {
      const Index at = task * size, m = std::min(size, M - at);
      std::vector<Mat> t(K);
      std::vector<Flags> outside(K);
      for (Index k = 0; k < K; ++k) {
        t[k] = T[k].middleCols(at, m);
        outside[k] = project_off(V.X, XX_inv_Xt, t[k]);
      }
      // the term columns are ordered by trait, then term: a = c K + k
      std::vector<Mat> h(q), Bh(q), HX(q);
      std::vector<Vec> r(q);
      std::vector<Vec> own(P * K * K);   // t_k' D_c^-1 t_l, per marker
      for (Index c = 0; c < P; ++c)
        for (Index k = 0; k < K; ++k) {
          const Index a = c * K + k;
          const Mat td = V.Dinv.col(c).asDiagonal() * t[k];
          h[a].noalias() = V.Z.transpose() * td;
          Bh[a].noalias() = V.B.middleCols(c * l, l) * h[a];
          HX[a].noalias() = -(h[a].transpose() * V.BX.middleRows(c * l, l));
          HX[a].middleCols(c * J, J).noalias() += td.transpose() * V.X;
          r[a].noalias() = td.transpose() * V.y.col(c);
          r[a].noalias() -= h[a].transpose() * V.By.segment(c * l, l);
          r[a].noalias() -= HX[a] * V.beta;
          for (Index e = 0; e < K; ++e)
            own[a * K + e] = td.cwiseProduct(t[e]).colwise().sum().transpose();
        }
      Mat S(q, q), Hx(q, P * J);
      Vec rs(q), b(q);
      for (Index i = 0; i < m; ++i) {
        if (skip[at + i]) continue;
        bool usable = true;
        for (Index k = 0; k < K; ++k) usable = usable && outside[k](i);
        if (!usable) continue;
        for (Index a = 0; a < q; ++a) {
          const Index c = a / K;
          rs(a) = r[a](i);
          Hx.row(a) = HX[a].row(i);
          for (Index e = 0; e <= a; ++e) {
            double s = -h[a].col(i).dot(Bh[e].col(i).segment(c * l, l));
            if (e / K == c) s += own[a * K + e % K](i);
            S(a, e) = S(e, a) = s;
          }
        }
        S.noalias() -= Hx * V.XX_inv * Hx.transpose();
        S = Mat(0.5 * (S + S.transpose()));
        double fall;
        if (!solve_terms(S, rs, b, fall)) continue;
        stat[at + i] =
            static_cast<double>(V.N() * P) * std::log(V.q0 / (V.q0 - fall));
        std::copy(b.data(), b.data() + q, beta + (at + i) * q);
        for (Index s = 0; s < sets; ++s) {
          const Index n = static_cast<Index>(stay[s].size());
          double less = 0.0;
          if (n) {
            Mat Sn(n, n);
            Vec rn(n), bn(n);
            for (Index a = 0; a < n; ++a) {
              rn(a) = rs(stay[s][a]);
              for (Index e = 0; e < n; ++e) Sn(a, e) = S(stay[s][a], stay[s][e]);
            }
            if (!solve_terms(Sn, rn, bn, less)) continue;
          }
          reduced[at + i + s * M] =
              static_cast<double>(V.N() * P) * std::log(V.q0 / (V.q0 - less));
        }
      }
    });
    UNPROTECT(1);
    return out;
  });
}

// For the screen of SNP pairs: `R`, the null residuals times V^-1, one column per
// whitened trait, and the residual sum of squares `q0`.
extern "C" SEXP indri_random_residuals(SEXP background) {
  return guarded("null residuals", [&]() -> SEXP {
    const Background* V =
        static_cast<const Background*>(R_ExternalPtrAddr(background));
    if (!V) throw std::runtime_error("the null model is gone");
    const Index P = V->P(), J = V->J(), l = V->l();
    const Vec inner = V->By - V->BX * V->beta;
    Mat R(V->N(), P);
    for (Index c = 0; c < P; ++c)
      R.col(c) = V->Dinv.col(c).cwiseProduct(
          V->y.col(c) - V->X * V->beta.segment(c * J, J) -
          V->Z * inner.segment(c * l, l));
    SEXP out = PROTECT(named_list({"R", "q0"}));
    SET_VECTOR_ELT(out, 0, wrap(R));
    SET_VECTOR_ELT(out, 1, Rf_ScalarReal(V->q0));
    UNPROTECT(1);
    return out;
  });
}

// The mean over the columns z of T of the P x P matrix with entries
// (e_c (x) z)' P (e_e (x) z), P being V^-1 with X taken off.
extern "C" SEXP indri_random_gram(SEXP background, SEXP T_, SEXP threads_) {
  return guarded("null model", [&]() -> SEXP {
    const Background* V =
        static_cast<const Background*>(R_ExternalPtrAddr(background));
    if (!V) throw std::runtime_error("the null model is gone");
    const MapMat T = matrix(T_);
    const Index P = V->P(), J = V->J(), l = V->l(), M = T.cols();
    std::vector<Mat> each(M);
    parallel_for(M, Rf_asInteger(threads_), [&](Index i) {
      Mat h = Mat::Zero(P * l, P), Hx(P, P * J);
      Vec own(P);
      for (Index c = 0; c < P; ++c) {
        const Vec zd = V->Dinv.col(c).cwiseProduct(T.col(i));
        h.col(c).segment(c * l, l).noalias() = V->Z.transpose() * zd;
        own(c) = zd.dot(T.col(i));
        Hx.row(c).noalias() = -(h.col(c).segment(c * l, l).transpose() *
                                V->BX.middleRows(c * l, l));
        Hx.row(c).segment(c * J, J).noalias() += zd.transpose() * V->X;
      }
      each[i] = -(h.transpose() * V->B * h) - Hx * V->XX_inv * Hx.transpose();
      each[i].diagonal() += own;
    });
    Mat mean = Mat::Zero(P, P);
    for (const Mat& one : each) mean += one / static_cast<double>(M);
    return wrap(Mat(0.5 * (mean + mean.transpose())));
  });
}
