#ifndef INDRI_REML_H
#define INDRI_REML_H

#include <cstring>
#include <stdexcept>

#include <Rinternals.h>

extern "C" {
SEXP indri_reml_fit(SEXP data, SEXP start, SEXP given, SEXP residual,
                    SEXP max_iter, SEXP gain_tol);
SEXP indri_reml_at(SEXP data, SEXP par);
}

#endif
