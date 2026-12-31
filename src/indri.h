// The routines R calls, registered in init.cpp.
#ifndef INDRI_H
#define INDRI_H

// without this, Rinternals.h defines macros such as length()
#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include <Rinternals.h>

extern "C" {
// reml.cpp
SEXP indri_reml_fit(SEXP data, SEXP start, SEXP given, SEXP residual,
                    SEXP max_iter, SEXP gain_tol);
SEXP indri_reml_at(SEXP data, SEXP par);
// scan.cpp
SEXP indri_rotate(SEXP Q, SEXP M, SEXP threads);
SEXP indri_scan_delta(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP each,
                      SEXP threads);
SEXP indri_scan_nested(SEXP terms, SEXP W, SEXP r0, SEXP X, SEXP XWX_inv,
                       SEXP q0, SEXP subsets, SEXP threads);
// scan_random.cpp
SEXP indri_random_delta(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP Z,
                        SEXP loadings, SEXP threads);
SEXP indri_random_null(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP Z,
                       SEXP loadings, SEXP delta, SEXP threads);
SEXP indri_random_background(SEXP Y, SEXP X, SEXP lambda, SEXP d, SEXP Z,
                             SEXP loadings, SEXP delta, SEXP threads);
SEXP indri_random_scan(SEXP background, SEXP terms, SEXP skip, SEXP without,
                       SEXP threads);
SEXP indri_random_residuals(SEXP background);
SEXP indri_random_gram(SEXP background, SEXP terms, SEXP threads);
// scan_pairs.cpp
SEXP indri_pairs_screen(SEXP codes, SEXP value, SEXP major, SEXP has_d, SEXP R,
                        SEXP q0, SEXP gamma_main, SEXP gamma_int, SEXP wanted,
                        SEXP least, SEXP chrom, SEXP pos, SEXP min_distance, SEXP limits, SEXP breaks,
                        SEXP multi, SEXP threads);
// scan_local.cpp
SEXP indri_local_test(SEXP L, SEXP X, SEXP lambda, SEXP groups, SEXP score,
                      SEXP refit);
// mgp.cpp
SEXP indri_mgp_values(SEXP M, SEXP Q, SEXP dims);
}

#endif
