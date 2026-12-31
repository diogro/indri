#include "indri.h"

#include <R_ext/Rdynload.h>

static const R_CallMethodDef calls[] = {
  {"indri_reml_fit", (DL_FUNC) &indri_reml_fit, 6},
  {"indri_reml_at", (DL_FUNC) &indri_reml_at, 2},
  {"indri_rotate", (DL_FUNC) &indri_rotate, 3},
  {"indri_scan_delta", (DL_FUNC) &indri_scan_delta, 6},
  {"indri_scan_nested", (DL_FUNC) &indri_scan_nested, 8},
  {"indri_random_delta", (DL_FUNC) &indri_random_delta, 7},
  {"indri_random_null", (DL_FUNC) &indri_random_null, 8},
  {"indri_random_background", (DL_FUNC) &indri_random_background, 8},
  {"indri_random_scan", (DL_FUNC) &indri_random_scan, 5},
  {"indri_random_residuals", (DL_FUNC) &indri_random_residuals, 1},
  {"indri_random_gram", (DL_FUNC) &indri_random_gram, 3},
  {"indri_pairs_screen", (DL_FUNC) &indri_pairs_screen, 17},
  {"indri_local_test", (DL_FUNC) &indri_local_test, 6},
  {"indri_mgp_values", (DL_FUNC) &indri_mgp_values, 3},
  {NULL, NULL, 0}
};

extern "C" void R_init_indri(DllInfo* dll) {
  R_registerRoutines(dll, NULL, calls, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
