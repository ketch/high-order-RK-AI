/* Own cross-check of the factored discriminant: for NPTS pseudo-random a0 modulo a prime p (default near 2^62),
   compare Res_D(C(a0,D), C_D(a0,D)) (formal degrees 54, 53; FLINT nmod_poly_resultant, zero when the degree drops)
   with lambda * prod_i A_i(a0)^{k_i}, where A_i^{k_i} are the factors listed in STATE.split (output of split.cpp)
   and lambda is fixed by the first point with nonzero value.
   Usage: discpoints EXPORT_FILE SPLIT_FILE NPTS SEED */
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#define A 90
#define DD 54
static fmpz_t C[DD + 1][A + 1];
int main(int argc, char **argv) {
  assert(argc == 5);
  for (int j = 0; j <= DD; j++) for (int i = 0; i <= A; i++) fmpz_init(C[j][i]);
  FILE *in = fopen(argv[1], "r"); assert(in);
  int n; assert(fscanf(in, "%d", &n) == 1);
  fmpz_t z, M; fmpz_init(z); fmpz_init(M);
  for (int k = 0; k < n; k++) {
    int i, j; assert(fscanf(in, "%d %d", &i, &j) == 2 && i >= 0 && i <= A && j >= 0 && j <= DD);
    assert(fmpz_fread(in, z) > 0 && fmpz_fread(in, M) > 0 && fmpz_is_one(M));
    fmpz_set(C[j][i], z);
  }
  fclose(in);
  /* factors */
  FILE *sp = fopen(argv[2], "r"); assert(sp);
  fmpz_poly_t F[64]; int mult[64], nf = 0, len; slong total = 0;
  while (fscanf(sp, "%d %d", &mult[nf], &len) == 2) {
    fmpz_poly_init(F[nf]);
    for (int i = 0; i < len; i++) { assert(fmpz_fread(sp, z) > 0); fmpz_poly_set_coeff_fmpz(F[nf], i, z); }
    total += mult[nf] * (slong) fmpz_poly_degree(F[nf]); nf++;
  }
  fclose(sp);
  printf("%d factors, total degree %ld\n", nf, total);
  ulong p = n_nextprime(UWORD(1) << 62, 1);
  flint_rand_t st; flint_rand_init(st); flint_rand_set_seed(st, atol(argv[4]), 1);
  nmod_poly_t f, g, h; nmod_poly_init(f, p); nmod_poly_init(g, p); nmod_poly_init(h, p);
  ulong lambda = 0; int npts = atoi(argv[3]), agree = 0, zero = 0;
  for (int t = 0; t < npts; t++) {
    ulong a0 = n_randint(st, p);
    nmod_poly_zero(f);
    for (int j = 0; j <= DD; j++) {
      ulong v = 0;
      for (int i = A; i >= 0; i--) v = n_addmod(n_mulmod2_preinv(v, a0, p, n_preinvert_limb(p)), fmpz_fdiv_ui(C[j][i], p), p);
      nmod_poly_set_coeff_ui(f, j, v);
    }
    ulong r = 0;
    if (nmod_poly_degree(f) == DD) { nmod_poly_derivative(g, f); r = nmod_poly_resultant(f, g); }
    ulong q = 1;
    for (int k = 0; k < nf; k++) {
      fmpz_poly_get_nmod_poly(h, F[k]);
      ulong v = nmod_poly_evaluate_nmod(h, a0);
      q = n_mulmod2_preinv(q, n_powmod2_ui_preinv(v, mult[k], p, n_preinvert_limb(p)), p, n_preinvert_limb(p));
    }
    if (!q) { zero++; continue; }
    ulong ratio = n_mulmod2_preinv(r, n_invmod(q, p), p, n_preinvert_limb(p));
    if (!lambda) lambda = ratio;
    if (ratio == lambda && lambda) agree++;
    else printf("MISMATCH at point %d\n", t);
  }
  printf("p %lu: %d of %d points agree with lambda * product (lambda %lu), %d points with zero product\n", p, agree, npts, lambda, zero);
  return agree == npts - zero ? 0 : 1;
}
