// extern "C" shim over fplll's integer LLL (mpz_t backend). LGPL-2.1+ library, linked dynamically.
#include <fplll.h>
#include <cstdlib>
#include <cstring>
using namespace fplll;
extern "C" {
// entries: rows*cols decimal strings (row-major). On success *out is a malloc'd array of
// rows*cols malloc'd decimal strings (free with fplll_shim_free). Returns fplll's status (0 = RED_SUCCESS), <0 on shim error.
int fplll_lll_reduce(int rows, int cols, const char **entries, double delta, double eta, char ***out) {
  try {
    ZZ_mat<mpz_t> M(rows, cols);
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++) M[i][j].set_str(entries[(size_t)i * cols + j]);
    int status = lll_reduction(M, delta, eta, LM_WRAPPER, FT_DEFAULT, 0, LLL_DEFAULT);
    char **res = (char **)malloc(sizeof(char *) * (size_t)rows * cols);
    if (!res) return -2;
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++) {
        mpz_t z; mpz_init(z); mpz_set(z, M[i][j].get_data());
        char *t = mpz_get_str(NULL, 10, z); mpz_clear(z);
        res[(size_t)i * cols + j] = t;
      }
    *out = res;
    return status;
  } catch (...) { return -1; }
}
void fplll_shim_free(int n, char **p) { if (!p) return; for (int i = 0; i < n; i++) free(p[i]); free(p); }
}
