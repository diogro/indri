// Shared by the compiled parts of indri: reading and returning R objects, a
// loop over threads, and one-dimensional minimisation.
//
// Eigen does the linear algebra everywhere, so the speed does not depend on
// the BLAS R was built with, and no BLAS threads are started.
#ifndef INDRI_COMMON_H
#define INDRI_COMMON_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

#include <Eigen/Dense>

#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#ifndef STRICT_R_HEADERS
#define STRICT_R_HEADERS
#endif
#include <R.h>
#include <Rinternals.h>

namespace indri {

using Eigen::Index;
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;
using Arr = Eigen::ArrayXd;
using MapMat = Eigen::Map<const Mat>;
using MapVec = Eigen::Map<const Vec>;
using Eigen::Lower;
using Eigen::Upper;

const double kInf = std::numeric_limits<double>::infinity();

// ---- R objects ------------------------------------------------------------

inline SEXP element(SEXP list, const char* name) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    if (!std::strcmp(CHAR(STRING_ELT(names, i)), name)) return VECTOR_ELT(list, i);
  return R_NilValue;
}

// The data must be double: the R side sees to it, and this catches a slip
// without the longjmp of REAL().
inline const double* doubles(SEXP x) {
  if (TYPEOF(x) != REALSXP) throw std::runtime_error("expected a double matrix");
  return REAL(x);
}

inline MapMat matrix(SEXP x) {
  const double* data = doubles(x);
  return MapMat(data, Rf_nrows(x), Rf_ncols(x));
}

inline MapVec vector(SEXP x) {
  const double* data = doubles(x);
  return MapVec(data, Rf_xlength(x));
}

inline std::vector<MapMat> matrices(SEXP list) {
  std::vector<MapMat> out;
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    out.push_back(matrix(VECTOR_ELT(list, i)));
  return out;
}

inline SEXP wrap(const Mat& M) {
  SEXP out = Rf_allocMatrix(REALSXP, static_cast<int>(M.rows()),
                            static_cast<int>(M.cols()));
  std::copy(M.data(), M.data() + M.size(), REAL(out));
  return out;
}

inline SEXP wrap(const Vec& v) {
  SEXP out = Rf_allocVector(REALSXP, v.size());
  std::copy(v.data(), v.data() + v.size(), REAL(out));
  return out;
}

inline SEXP wrap(const std::vector<Mat>& Ms) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(Ms.size())));
  for (size_t i = 0; i < Ms.size(); ++i)
    SET_VECTOR_ELT(out, static_cast<R_xlen_t>(i), wrap(Ms[i]));
  UNPROTECT(1);
  return out;
}

inline SEXP named_list(const std::vector<const char*>& names) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(names.size())));
  SEXP labels = PROTECT(Rf_allocVector(STRSXP, Rf_xlength(out)));
  for (size_t i = 0; i < names.size(); ++i)
    SET_STRING_ELT(labels, static_cast<R_xlen_t>(i), Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, labels);
  UNPROTECT(2);
  return out;
}

// C++ exceptions must not cross into R, nor R errors skip C++ destructors:
// `body` returns an unprotected SEXP or throws.
template <typename Body>
SEXP guarded(const char* what, Body body) {
  char message[256] = "";
  SEXP out = R_NilValue;
  try {
    out = body();
  } catch (const std::exception& e) {
    std::strncpy(message, e.what(), sizeof(message) - 1);
  } catch (...) {
    std::strncpy(message, "unknown C++ error", sizeof(message) - 1);
  }
  if (message[0]) Rf_error("%s: %s", what, message);
  return out;
}

// ---- threads --------------------------------------------------------------

// Runs task(0), ..., task(n - 1) on up to `threads` threads. A task must not
// touch the R API, and writes only its own part of the result, so the numbers
// do not depend on the number of threads. The first exception is rethrown.
template <typename Task>
void parallel_for(Index n, int threads, const Task& task) {
  threads = static_cast<int>(std::min<Index>(std::max(threads, 1), n));
  if (threads <= 1) {
    for (Index i = 0; i < n; ++i) task(i);
    return;
  }
  std::atomic<Index> next(0);
  std::exception_ptr error;
  std::mutex lock;
  const auto work = [&]() {
    for (Index i = next++; i < n; i = next++) {
      try {
        task(i);
      } catch (...) {
        std::lock_guard<std::mutex> hold(lock);
        if (!error) error = std::current_exception();
        next = n;
      }
    }
  };
  std::vector<std::thread> pool;
  try {
    for (int t = 1; t < threads; ++t) pool.emplace_back(work);
  } catch (...) {
    // no more threads to be had: the ones running share the work
  }
  work();
  for (std::thread& t : pool) t.join();
  if (error) std::rethrow_exception(error);
}

// ---- minimisation ---------------------------------------------------------

// Brent's method on [a, b], with the steps of R's optimize(), so that a
// criterion moved from R to C++ ends at the same point.
template <typename F>
double minimise(double a, double b, double tol, const F& f) {
  const double c = (3.0 - std::sqrt(5.0)) * 0.5;
  const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
  const auto value = [&](double x) {
    const double y = f(x);
    return std::isfinite(y) ? y : std::numeric_limits<double>::max();
  };
  double v = a + c * (b - a), w = v, x = v;
  double d = 0.0, e = 0.0;
  double fx = value(x), fv = fx, fw = fx;
  const double tol3 = tol / 3.0;
  for (;;) {
    const double middle = (a + b) * 0.5;
    const double tol1 = eps * std::fabs(x) + tol3;
    const double t2 = tol1 * 2.0;
    if (std::fabs(x - middle) <= t2 - (b - a) * 0.5) break;
    double p = 0.0, q = 0.0, r = 0.0;
    if (std::fabs(e) > tol1) {          // a parabola through the three points
      r = (x - w) * (fx - fv);
      q = (x - v) * (fx - fw);
      p = (x - v) * q - (x - w) * r;
      q = (q - r) * 2.0;
      if (q > 0.0) p = -p; else q = -q;
      r = e;
      e = d;
    }
    double u;
    if (std::fabs(p) >= std::fabs(q * 0.5 * r) || p <= q * (a - x) ||
        p >= q * (b - x)) {             // golden section
      e = x < middle ? b - x : a - x;
      d = c * e;
    } else {
      d = p / q;
      u = x + d;
      if (u - a < t2 || b - u < t2) d = x >= middle ? -tol1 : tol1;
    }
    u = std::fabs(d) >= tol1 ? x + d : (d > 0.0 ? x + tol1 : x - tol1);
    const double fu = value(u);
    if (fu <= fx) {
      if (u < x) b = x; else a = x;
      v = w; w = x; x = u;
      fv = fw; fw = fx; fx = fu;
    } else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x) {
        v = w; fv = fw;
        w = u; fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u; fv = fu;
      }
    }
  }
  return x;
}

}  // namespace indri

#endif
