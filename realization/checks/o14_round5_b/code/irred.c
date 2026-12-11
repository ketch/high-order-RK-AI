/* Step 3 (laptop version): degree patterns of F modulo primes, subset-sum intersection,
   and optionally a full FLINT factorization over Z.
   usage: irred eliminantfile nprimes startprime [full] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

int main(int argc, char **argv)
{
    FILE *fp = fopen(argv[1], "r");
    long np = atol(argv[2]);
    ulong pr = strtoul(argv[3], NULL, 10);
    int full = argc > 4;
    fmpz_poly_t F; fmpz_poly_init(F);
    char *buf = malloc(1 << 20);
    long i = 0;
    fmpz_t c; fmpz_init(c);
    while (fgets(buf, 1 << 20, fp)) {
        if (strlen(buf) < 1) continue;
        buf[strcspn(buf, "\r\n")] = 0;
        if (strlen(buf) == 0) continue;
        fmpz_set_str(c, buf, 10);
        fmpz_poly_set_coeff_fmpz(F, i++, c);
    }
    long n = fmpz_poly_degree(F);
    fmpz_poly_content(c, F);
    printf("degree %ld, content ", n); fmpz_print(c); printf(", max coefficient bits %ld\n", (long) FLINT_ABS(fmpz_poly_max_bits(F)));
    char *poss = calloc(n + 1, 1), *ss = calloc(n + 1, 1);
    for (i = 0; i <= n; i++) poss[i] = 1;
    long used = 0, skipped = 0, firstzero = 0;
    while (used < np) {
        pr = n_nextprime(pr, 1);
        nmod_poly_t f, g, d; nmod_poly_init(f, pr); nmod_poly_init(g, pr); nmod_poly_init(d, pr);
        fmpz_poly_get_nmod_poly(f, F);
        if (nmod_poly_degree(f) != n) { skipped++; goto next; }
        nmod_poly_derivative(d, f); nmod_poly_gcd(g, f, d);
        if (nmod_poly_degree(g) != 0) { skipped++; goto next; }
        {
            nmod_poly_factor_t fac; nmod_poly_factor_init(fac);
            nmod_poly_factor(fac, f);
            memset(ss, 0, n + 1); ss[0] = 1;
            for (long k = 0; k < fac->num; k++) {
                long dk = nmod_poly_degree(fac->p + k);
                for (long j = n; j >= dk; j--) if (ss[j - dk]) ss[j] = 1;
            }
            long nposs = 0;
            for (long j = 0; j <= n; j++) { poss[j] &= ss[j]; if (j > 0 && j < n && poss[j]) nposs++; }
            used++;
            if (used <= 10 || (nposs == 0 && firstzero == 0)) {
                printf("p = %lu: %ld factors, degrees", pr, (long) fac->num);
                for (long k = 0; k < fac->num; k++) printf(" %ld", (long) nmod_poly_degree(fac->p + k));
                printf(" -> possible proper rational factor degrees remaining %ld\n", nposs);
            }
            if (nposs == 0 && firstzero == 0) firstzero = used;
            nmod_poly_factor_clear(fac);
        }
    next:
        nmod_poly_clear(f); nmod_poly_clear(g); nmod_poly_clear(d);
    }
    long nposs = 0;
    for (long j = 1; j < n; j++) if (poss[j]) nposs++;
    printf("primes used %ld (skipped %ld); possible proper factor degrees remaining %ld; first reached zero after %ld primes\n",
           used, skipped, nposs, firstzero);
    if (full) {
        fmpz_poly_factor_t fz; fmpz_poly_factor_init(fz);
        fmpz_poly_factor(fz, F);
        printf("FLINT fmpz_poly_factor: %ld factors:", (long) fz->num);
        for (long k = 0; k < fz->num; k++) printf(" (deg %ld, mult %ld)", (long) fmpz_poly_degree(fz->p + k), (long) fz->exp[k]);
        printf("\n");
        fmpz_poly_factor_clear(fz);
    }
    return 0;
}
