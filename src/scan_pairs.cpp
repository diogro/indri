// The screen of indri_epistasis(): an approximate interaction test of every
// pair of SNPs, to choose the pairs that R then fits exactly.
//
// The exact test rotates the products of two SNPs by the eigenvectors of A,
// N^2 operations per product. The numerators of a score test need no rotation:
// with R_c = V_c^-1 r_c the weighted null residuals of whitened trait c in the
// order of the individuals, the numerator of the product x o y is
//   (x o y)' R_c = x' diag(R_c) y,
// an entry of a matrix product that does all pairs of a block at once. The
// denominators z'V_c^-1 z are taken as gamma_c z'z, with gamma_c the mean ratio
// over a sample of terms (one for main effects, one for products), and all the
// moments z'z follow from the counts of the nine two-locus genotypes.
//
// Codes are per SNP: (a, d) values for genotypes 0, 1, 2 and zero where the
// genotype is missing. See R/epistasis.R for the coding and the model.

#include "indri.h"
#include "common.h"

namespace {

using namespace indri;
using MatF = Eigen::MatrixXf;

const Index kSnps = 64;            // SNPs per side of a block of pairs
const int kInteractions = 4;       // aa, ad, da, dd
const int kTests = 1 + kInteractions;

struct Hit { int i, j, trait; };

// What a pair can estimate, from its genotype counts n[g][h]: an interaction
// needs `least` individuals in every cell of its table, where an additive
// factor has two classes (the commoner homozygote, or a carrier of the other
// allele)
// and a dominance factor three. The R side has the same rule.
struct Usable {
  bool on[kInteractions];
  int size;
};

// The terms of a pair: main effects (a1, d1, a2, d2) and interactions.
struct Pair {
  int n_main, n_int;
  int main[4], inter[kInteractions];
};

Usable usable(const double n[3][3], int major1, int major2, const int* wanted,
              double least) {
  const auto cells = [&](bool full1, bool full2) {
    double low = kInf;
    for (int g = 0; g < (full1 ? 3 : 2); ++g)
      for (int h = 0; h < (full2 ? 3 : 2); ++h) {
        double count = 0.0;
        for (int x = 0; x < 3; ++x) {
          if (full1 ? x != g : (x == major1) != (g == 1)) continue;
          for (int y = 0; y < 3; ++y) {
            if (full2 ? y != h : (y == major2) != (h == 1)) continue;
            count += n[x][y];
          }
        }
        low = std::min(low, count);
      }
    return low >= least;
  };
  Usable u;
  u.size = 0;
  for (int k = 0; k < kInteractions; ++k) {
    u.on[k] = wanted[k] && cells(k >= 2, k == 1 || k == 3);
    u.size += u.on[k];
  }
  return u;
}

}  // namespace

// codes: N x M integers 0, 1, 2 or NA. value: 6 x M, the additive codes of the
// three genotypes and then the dominance codes. major: 3-level index (0 or 2)
// of the genotype that non-carriers have. has_d: SNPs with a dominance term.
// limits: 2 x 4, the statistics above which a joint test of 1..4 terms and a
// one-term test are kept. SNPs of one chromosome closer than min_distance are
// not a pair of the scan. breaks: bins x 4, for the histogram of each df.
extern "C" SEXP indri_pairs_screen(SEXP codes_, SEXP value_, SEXP major_,
                                   SEXP has_d_, SEXP R_, SEXP q0_,
                                   SEXP gamma_main_, SEXP gamma_int_,
                                   SEXP wanted_, SEXP least_, SEXP chrom_,
                                   SEXP pos_, SEXP min_distance_,
                                   SEXP limits_,
                                   SEXP breaks_, SEXP multi_, SEXP threads_) {
  return guarded("pair screen", [&]() -> SEXP {
    const Index N = Rf_nrows(codes_), M = Rf_ncols(codes_);
    const int* codes = INTEGER(codes_);
    const int* major = INTEGER(major_);
    const int* has_d = LOGICAL(has_d_);
    const int* wanted = LOGICAL(wanted_);
    const MapMat value = matrix(value_), limits = matrix(limits_),
                 breaks = matrix(breaks_);
    const MatF R = matrix(R_).cast<float>();
    const MapVec q0 = vector(q0_), gm = vector(gamma_main_),
                 gi = vector(gamma_int_);
    const double least = Rf_asReal(least_);
    const int* chrom = INTEGER(chrom_);
    const MapVec pos = vector(pos_);
    const double min_distance = Rf_asReal(min_distance_);
    const bool multi = Rf_asLogical(multi_);
    const Index C = R.cols(), bins = breaks.rows() + 1;
    const Index traits = multi ? 1 : C;
    const double q_all = q0.sum();

    // the coded SNPs, additive then dominance, and the indicators
    const auto coded = [&](Index at, Index m, MatF& T, MatF& I) {
      T.setZero(N, 2 * m);
      I.setZero(N, 3 * m);
      for (Index s = 0; s < m; ++s)
        for (Index i = 0; i < N; ++i) {
          const int g = codes[(at + s) * N + i];
          if (g == NA_INTEGER) continue;
          T(i, s) = static_cast<float>(value(g, at + s));
          T(i, m + s) = static_cast<float>(value(3 + g, at + s));
          I(i, g * m + s) = 1.0f;
        }
    };
    const Index n_blocks = (M + kSnps - 1) / kSnps;

    // numerators of the main effects, trait x (a, d) x SNP
    Mat main(C, 2 * M);
    parallel_for(n_blocks, Rf_asInteger(threads_), [&](Index b) {
      const Index at = b * kSnps, m = std::min(kSnps, M - at);
      MatF T, I;
      coded(at, m, T, I);
      const MatF s = R.transpose() * T;
      for (Index k = 0; k < m; ++k) {
        main.col(2 * (at + k)) = s.col(k).cast<double>();
        main.col(2 * (at + k) + 1) = s.col(m + k).cast<double>();
      }
    });

    const Index tasks = n_blocks * (n_blocks + 1) / 2;
    std::vector<std::vector<Hit>> hits(tasks);
    std::vector<double> counts(bins * kTests, 0.0);
    double tested = 0.0, untested = 0.0;
    std::mutex lock;

    parallel_for(tasks, Rf_asInteger(threads_), [&](Index task) {
      // task -> (row block, column block) of the upper triangle
      Index b2 = static_cast<Index>((std::sqrt(8.0 * task + 1.0) - 1.0) / 2.0);
      while (b2 * (b2 + 1) / 2 > task) --b2;
      while ((b2 + 1) * (b2 + 2) / 2 <= task) ++b2;
      const Index b1 = task - b2 * (b2 + 1) / 2;
      const Index at1 = b1 * kSnps, m1 = std::min(kSnps, M - at1);
      const Index at2 = b2 * kSnps, m2 = std::min(kSnps, M - at2);
      MatF T1, I1, T2, I2;
      coded(at1, m1, T1, I1);
      coded(at2, m2, T2, I2);
      const MatF cells = I1.transpose() * I2;
      // numerators: trait x interaction x pair
      std::vector<float> top(static_cast<size_t>(C * kInteractions * m1 * m2));
      MatF RT, S;
      for (Index c = 0; c < C; ++c) {
        RT.noalias() = R.col(c).asDiagonal() * T2;
        S.noalias() = T1.transpose() * RT;
        for (Index j = 0; j < m2; ++j)
          for (Index i = 0; i < m1; ++i) {
            float* to = &top[((j * m1 + i) * kInteractions) * C + c];
            to[0] = S(i, j);
            to[C] = S(i, m2 + j);
            to[2 * C] = S(m1 + i, j);
            to[3 * C] = S(m1 + i, m2 + j);
          }
      }

      std::vector<double> local(bins * kTests, 0.0);
      double done = 0.0, skipped = 0.0;
      Mat u(C, kInteractions), solved(C, kInteractions), sm(C, 4);
      Vec fall_main(C), fall_int(C);
      Mat fall_one(C, kInteractions);
      for (Index j = 0; j < m2; ++j) for (Index i = 0; i < m1; ++i) {
        const Index s1 = at1 + i, s2 = at2 + j;
        if (s1 >= s2) continue;
        if (chrom[s1] == chrom[s2] && std::fabs(pos(s1) - pos(s2)) < min_distance)
          continue;
        double n[3][3], total = 0.0;
        for (int g = 0; g < 3; ++g)
          for (int h = 0; h < 3; ++h) {
            n[g][h] = std::round(cells(g * m1 + i, h * m2 + j));
            total += n[g][h];
          }
        const Usable on = usable(n, major[s1], major[s2], wanted, least);
        if (!on.size) { ++skipped; continue; }

        // moments about the mean of the four main effects and four products
        Eigen::Matrix<double, 8, 8> Z = Eigen::Matrix<double, 8, 8>::Zero();
        Eigen::Matrix<double, 8, 1> mean = Eigen::Matrix<double, 8, 1>::Zero();
        for (int g = 0; g < 3; ++g)
          for (int h = 0; h < 3; ++h) {
            if (n[g][h] == 0.0) continue;
            const double a1 = value(g, s1), d1 = value(3 + g, s1);
            const double a2 = value(h, s2), d2 = value(3 + h, s2);
            Eigen::Matrix<double, 8, 1> z;
            z << a1, d1, a2, d2, a1 * a2, a1 * d2, d1 * a2, d1 * d2;
            Z.noalias() += n[g][h] * z * z.transpose();
            mean += n[g][h] * z;
          }
        Z -= mean * mean.transpose() / total;

        Pair p;
        p.n_main = 0;
        p.n_int = 0;
        for (int k = 0; k < 4; ++k)
          if (k % 2 == 0 || has_d[k < 2 ? s1 : s2]) p.main[p.n_main++] = k;
        for (int k = 0; k < kInteractions; ++k)
          if (on.on[k]) p.inter[p.n_int++] = k;
        const int a = p.n_main, b = p.n_int;
        Mat Smm(a, a), Sim(b, a), Sii(b, b);
        for (int r = 0; r < a; ++r)
          for (int c = 0; c < a; ++c) Smm(r, c) = Z(p.main[r], p.main[c]);
        for (int r = 0; r < b; ++r) {
          for (int c = 0; c < a; ++c) Sim(r, c) = Z(4 + p.inter[r], p.main[c]);
          for (int c = 0; c < b; ++c) Sii(r, c) = Z(4 + p.inter[r], 4 + p.inter[c]);
        }
        // correlation scale, so that one bound finds collinear terms
        const Vec em = Smm.diagonal().cwiseSqrt().cwiseInverse();
        const Vec ei = Sii.diagonal().cwiseSqrt().cwiseInverse();
        if (!em.allFinite() || !ei.allFinite()) { ++skipped; continue; }
        const Eigen::SelfAdjointEigenSolver<Mat> eig(
            Mat(em.asDiagonal() * Smm * em.asDiagonal()));
        if (!(eig.eigenvalues()(0) > 1e-8)) { ++skipped; continue; }
        const Mat main_inv = em.asDiagonal() *
            Mat(eig.eigenvectors() * eig.eigenvalues().cwiseInverse().asDiagonal() *
                eig.eigenvectors().transpose()) * em.asDiagonal();
        const Mat B = Sim * main_inv;
        const Eigen::SelfAdjointEigenSolver<Mat> left(
            Mat(ei.asDiagonal() * (Sii - B * Sim.transpose()) * ei.asDiagonal()));
        if (!(left.eigenvalues()(0) > 1e-8)) { ++skipped; continue; }
        const Mat C_inv = ei.asDiagonal() *
            Mat(left.eigenvectors() * left.eigenvalues().cwiseInverse().asDiagonal() *
                left.eigenvectors().transpose()) * ei.asDiagonal();
        ++done;

        for (int k = 0; k < a; ++k)
          sm.col(k) = main.col(2 * (p.main[k] < 2 ? s1 : s2) + p.main[k] % 2);
        const float* from = &top[((j * m1 + i) * kInteractions) * C];
        for (int k = 0; k < b; ++k)
          u.col(k) = Eigen::Map<const Eigen::VectorXf>(from + p.inter[k] * C, C)
                         .cast<double>();
        u.leftCols(b).noalias() -= sm.leftCols(a) * B.transpose();
        solved.leftCols(b).noalias() = u.leftCols(b) * C_inv;
        fall_int = solved.leftCols(b).cwiseProduct(u.leftCols(b))
                       .rowwise().sum().cwiseQuotient(gi);
        fall_main = Mat(sm.leftCols(a) * main_inv).cwiseProduct(sm.leftCols(a))
                        .rowwise().sum().cwiseQuotient(gm);
        for (int k = 0; k < b; ++k)
          fall_one.col(k) = solved.col(k).cwiseAbs2().cwiseQuotient(gi) / C_inv(k, k);

        for (Index t = 0; t < traits; ++t) {
          const double q_main = multi ? q_all - fall_main.sum()
                                      : q0(t) - fall_main(t);
          const double by = multi ? fall_int.sum() : fall_int(t);
          // the falls are approximate: never let them use up the residual
          const double q_full = std::max(q_main - by, 1e-3 * q_main);
          const double scale = static_cast<double>(multi ? N * C : N);
          const auto tally = [&](int test, int df, double stat) {
            const double* first = breaks.col(df).data();
            local[test * bins +
                  (std::upper_bound(first, first + bins - 1, stat) - first)] += 1.0;
          };
          const double joint = scale * std::log(q_main / q_full);
          tally(0, b - 1, joint);
          bool keep = joint >= limits(0, b - 1);
          for (int k = 0; k < b; ++k) {
            const double fall = multi ? fall_one.col(k).sum() : fall_one(t, k);
            const double one = scale * std::log1p(fall / q_full);
            tally(1 + p.inter[k], 0, one);
            keep = keep || one >= limits(1, 0);
          }
          if (keep)
            hits[task].push_back({static_cast<int>(s1) + 1,
                                  static_cast<int>(s2) + 1,
                                  static_cast<int>(t) + 1});
        }
      }
      std::lock_guard<std::mutex> hold(lock);
      tested += done;
      untested += skipped;
      for (size_t k = 0; k < local.size(); ++k) counts[k] += local[k];
    });

    R_xlen_t size = 0;
    for (const auto& h : hits) size += static_cast<R_xlen_t>(h.size());
    SEXP out = PROTECT(named_list({"i", "j", "trait", "counts", "tested", "untested"}));
    SEXP columns[3];
    for (int k = 0; k < 3; ++k) {
      columns[k] = Rf_allocVector(INTSXP, size);
      SET_VECTOR_ELT(out, k, columns[k]);
    }
    R_xlen_t at = 0;
    for (const auto& h : hits)
      for (const Hit& one : h) {
        INTEGER(columns[0])[at] = one.i;
        INTEGER(columns[1])[at] = one.j;
        INTEGER(columns[2])[at++] = one.trait;
      }
    SET_VECTOR_ELT(out, 3, wrap(Mat(Eigen::Map<Mat>(counts.data(), bins, kTests))));
    SET_VECTOR_ELT(out, 4, Rf_ScalarReal(tested));
    SET_VECTOR_ELT(out, 5, Rf_ScalarReal(untested));
    UNPROTECT(1);
    return out;
  });
}
