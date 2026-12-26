// extern "C" shim over fplll's integer LLL (mpz_t backend).
// fplll is LGPL-2.1-or-later; it is linked dynamically (never vendored or
// statically linked), see research/rsa_classical_leads_20261129/coprsa/ffi/.
//
// Return codes of fplll_lll_reduce:
//    0  success (fplll RED_SUCCESS)
//   >0  fplll's own failure status (RED_*; see fplll/defs.h)
//   -1  C++ exception          -2  allocation failure
//   -3  an entry is not a decimal integer    -4  bad arguments
#include <fplll.h>
#include <cstdlib>
#include <cstring>

using namespace fplll;

extern "C" {

// entries: rows*cols NUL-terminated decimal strings, row-major.  On success
// *out is a malloc'd array of rows*cols malloc'd decimal strings, to be
// released with fplll_shim_free(rows*cols, *out).  On any error *out is left
// untouched and nothing is leaked.
int fplll_lll_reduce(int rows, int cols, const char **entries, double delta,
                     double eta, char ***out) {
  if (rows <= 0 || cols <= 0 || !entries || !out) return -4;
  char **res = NULL;
  size_t made = 0;
  size_t total = (size_t)rows * (size_t)cols;
  try {
    ZZ_mat<mpz_t> M(rows, cols);
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++) {
        const char *s = entries[(size_t)i * cols + j];
        if (!s || mpz_set_str(M[i][j].get_data(), s, 10) != 0) return -3;
      }
    int status = lll_reduction(M, delta, eta, LM_WRAPPER, FT_DEFAULT, 0, LLL_DEFAULT);
    if (status != 0) return status;
    res = (char **)calloc(total, sizeof(char *));
    if (!res) return -2;
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++) {
        char *t = mpz_get_str(NULL, 10, M[i][j].get_data());
        if (!t) {
          for (size_t k = 0; k < made; k++) free(res[k]);
          free(res);
          return -2;
        }
        res[made++] = t;
      }
    *out = res;
    return 0;
  } catch (...) {
    if (res) {
      for (size_t k = 0; k < made; k++) free(res[k]);
      free(res);
    }
    return -1;
  }
}

void fplll_shim_free(int n, char **p) {
  if (!p) return;
  for (int i = 0; i < n; i++) free(p[i]);
  free(p);
}

}
