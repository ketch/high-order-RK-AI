/* Own check of the header factorization H = const * prod(small^m) * F and of the irreducibility of F.
   Usage: hfactor HEADER_LINE_FILE SMALL_FILE FULLFACTOR(0/1) PRIME_START NPRIMES
   HEADER_LINE_FILE: one line, coefficients of H in ascending powers of a.
   SMALL_FILE: lines "m n c_0 ... c_{n-1}" (factor of degree n-1 with multiplicity m), as in ChatGPT's .small files.
   Divides exactly over Z (asserting zero remainder), checks each small factor irreducible (FLINT),
   then for NPRIMES primes from PRIME_START on at which F reduces squarefree at full degree, intersects the
   subset sums of the modular factor degrees; optionally factors F over Z with FLINT. */
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
static void read_line_poly(fmpz_poly_t h, FILE *f) {
  fmpz_t c; fmpz_init(c); slong i = 0; fmpz_poly_zero(h);
  int ch;
  while (1) {
    ch = fgetc(f); while (ch == ' ') ch = fgetc(f);
    if (ch == '\n' || ch == EOF) break;
    ungetc(ch, f);
    assert(fmpz_fread(f, c) > 0);
    fmpz_poly_set_coeff_fmpz(h, i++, c);
  }
  fmpz_clear(c);
}
int main(int argc, char **argv) {
  assert(argc == 6);
  fmpz_poly_t H, A, P, Q, R; fmpz_poly_init(H); fmpz_poly_init(A); fmpz_poly_init(P); fmpz_poly_init(Q); fmpz_poly_init(R);
  FILE *f = fopen(argv[1], "r"); assert(f); read_line_poly(H, f); fclose(f);
  printf("deg H %ld, max bits %ld\n", fmpz_poly_degree(H), fmpz_poly_max_bits(H));
  f = fopen(argv[2], "r"); assert(f);
  int m, n;
  while (fscanf(f, "%d %d", &m, &n) == 2) {
    fmpz_poly_zero(A); fmpz_t c; fmpz_init(c);
    for (int i = 0; i < n; i++) { assert(fmpz_fread(f, c) > 0); fmpz_poly_set_coeff_fmpz(A, i, c); }
    fmpz_poly_factor_t fa; fmpz_poly_factor_init(fa); fmpz_poly_factor(fa, A);
    int irr = (fa->num == 1 && fa->exp[0] == 1);
    for (int k = 0; k < m; k++) { int ok = fmpz_poly_divides(Q, H, A); assert(ok); fmpz_poly_swap(H, Q); }
    fmpz_poly_divrem(Q, R, H, A);
    printf("small factor degree %d multiplicity %d irreducible %d; further divisible %d\n", n - 1, m, irr, fmpz_poly_is_zero(R));
    assert(irr);
    fmpz_poly_factor_clear(fa); fmpz_clear(c);
  }
  fclose(f);
  slong d = fmpz_poly_degree(H);
  fmpz_t ct; fmpz_init(ct); fmpz_poly_content(ct, H); fmpz_poly_scalar_divexact_fmpz(H, H, ct);
  printf("quotient F degree %ld, max bits %ld\n", d, fmpz_poly_max_bits(H));
  /* modular subset sums */
  char *poss = calloc(d + 1, 1); for (slong i = 0; i <= d; i++) poss[i] = 1;
  ulong p = strtoul(argv[4], 0, 10); int np = atoi(argv[5]), used = 0;
  while (used < np) {
    p = n_nextprime(p, 1);
    nmod_poly_t g; nmod_poly_init(g, p); fmpz_poly_get_nmod_poly(g, H);
    if (nmod_poly_degree(g) != d) { nmod_poly_clear(g); continue; }
    nmod_poly_factor_t fac; nmod_poly_factor_init(fac); nmod_poly_factor(fac, g);
    int sqf = 1; for (slong i = 0; i < fac->num; i++) if (fac->exp[i] != 1) sqf = 0;
    if (!sqf) { nmod_poly_factor_clear(fac); nmod_poly_clear(g); continue; }
    char *ss = calloc(d + 1, 1); ss[0] = 1;
    printf("p %lu degrees", p);
    for (slong i = 0; i < fac->num; i++) {
      slong e = nmod_poly_degree(fac->p + i); printf(" %ld", e);
      for (slong s = d; s >= e; s--) if (ss[s - e]) ss[s] = 1;
    }
    slong left = 0; for (slong s = 0; s <= d; s++) { poss[s] &= ss[s]; left += poss[s]; }
    printf("; possible degrees left %ld\n", left);
    free(ss); nmod_poly_factor_clear(fac); nmod_poly_clear(g); used++;
  }
  slong left = 0; for (slong s = 1; s < d; s++) left += poss[s];
  printf("proper factor degrees possible after %d primes: %ld -> %s\n", np, left, left ? "NOT CERTIFIED" : "F irreducible over Q");
  if (atoi(argv[3])) {
    clock_t t0 = clock();
    fmpz_poly_factor_t fa; fmpz_poly_factor_init(fa); fmpz_poly_factor(fa, H);
    printf("FLINT factorization over Z: %ld factor(s), degrees", fa->num);
    for (slong i = 0; i < fa->num; i++) printf(" %ld^%ld", fmpz_poly_degree(fa->p + i), fa->exp[i]);
    printf(" (%.1f s)\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
  }
  return 0;
}
