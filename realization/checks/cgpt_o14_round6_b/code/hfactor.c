/* Checker B, round 6 (own code): factorization of the identity header H over Z.
   usage: hfactor HEADER(one line, ascending integer coefficients) SMALLFILE NPRIMES STARTPRIME PRES ARES [full]
   SMALLFILE: lines "ascending integer coefficients" of candidate small irreducible factors (here (a-1),
   6a^2-15a+10 and the R_d computed from our own Res_D(P(0),Q(0))).
   Divides H by each candidate as often as exactly possible, reports the multiplicities, then for the
   quotient F: degree, content, squarefreeness, the subset sums of the factor degrees modulo NPRIMES primes
   > STARTPRIME (squarefree full-degree reductions only), and the root ARES modulo PRES (simple root of F,
   and not a root of the removed factors). With "full": FLINT fmpz_poly_factor of the complete H. */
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

static long read_line_poly(fmpz_poly_t P, FILE *fp)
{   /* reads whitespace-separated integers up to the end of the current line */
    static char tok[1 << 17];
    long i = 0; int ch; long k = 0;
    fmpz_t c; fmpz_init(c);
    fmpz_poly_zero(P);
    while (1) {
        ch = fgetc(fp);
        if (ch == EOF || ch == '\n' || ch == ' ' || ch == '\t' || ch == '\r') {
            if (k > 0) {
                tok[k] = 0;
                if (fmpz_set_str(c, tok, 10) != 0) { fprintf(stderr, "bad token\n"); exit(2); }
                fmpz_poly_set_coeff_fmpz(P, i++, c); k = 0;
            }
            if (ch == EOF || ch == '\n') break;
        } else {
            if (k >= (1 << 17) - 1) { fprintf(stderr, "token too long\n"); exit(2); }
            tok[k++] = (char) ch;
        }
    }
    fmpz_clear(c);
    return i;   /* number of coefficients read */
}

int main(int argc, char **argv)
{
    if (argc < 7) { fprintf(stderr, "usage\n"); return 2; }
    FILE *fh = fopen(argv[1], "r"), *fs = fopen(argv[2], "r");
    long np = atol(argv[3]); ulong pr = strtoul(argv[4], NULL, 10);
    ulong pres = strtoul(argv[5], NULL, 10), ares = strtoul(argv[6], NULL, 10);
    int full = argc > 7;
    fmpz_poly_t H, F, G, Q, R, Hd; fmpz_poly_init(H); fmpz_poly_init(F); fmpz_poly_init(G);
    fmpz_poly_init(Q); fmpz_poly_init(R); fmpz_poly_init(Hd);
    long nc = read_line_poly(H, fh);
    fmpz_t c; fmpz_init(c);
    fmpz_poly_content(c, H);
    printf("H: %ld coefficients, degree %ld, leading coefficient nonzero %d, content ", nc, (long) fmpz_poly_degree(H),
           nc - 1 == fmpz_poly_degree(H));
    fmpz_print(c); printf(", max coefficient bits %ld\n", (long) FLINT_ABS(fmpz_poly_max_bits(H)));
    fmpz_poly_set(F, H);
    fmpz_poly_t small[16]; int ns = 0;
    while (ns < 16) {
        fmpz_poly_init(small[ns]);
        long k = read_line_poly(small[ns], fs);
        if (k == 0) { fmpz_poly_clear(small[ns]); break; }
        ns++;
    }
    for (int s = 0; s < ns; s++) {
        long m = 0;
        while (1) {
            fmpz_poly_divrem(Q, R, F, small[s]);
            if (!fmpz_poly_is_zero(R)) break;
            fmpz_poly_set(F, Q); m++;
        }
        printf("candidate factor %d (degree %ld): exact multiplicity in H %ld\n", s, (long) fmpz_poly_degree(small[s]), m);
    }
    long n = fmpz_poly_degree(F);
    fmpz_poly_content(c, F);
    printf("quotient F: degree %ld, content ", n); fmpz_print(c); printf("\n");
    fmpz_poly_derivative(Hd, F); fmpz_poly_gcd(G, F, Hd);
    printf("gcd(F, F') degree %ld (0 = squarefree over Q)\n", (long) fmpz_poly_degree(G));
    for (int s = 0; s < ns; s++) {
        fmpz_poly_gcd(G, F, small[s]);
        printf("gcd(F, candidate %d) degree %ld\n", s, (long) fmpz_poly_degree(G));
    }
    fflush(stdout);
    /* degree patterns modulo primes */
    char *poss = calloc(n + 1, 1), *ss = calloc(n + 1, 1);
    for (long i = 0; i <= n; i++) poss[i] = 1;
    long used = 0, skipped = 0;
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
            for (long j = 1; j < n; j++) { poss[j] &= ss[j]; if (poss[j]) nposs++; }
            used++;
            printf("p = %lu: %ld factors, degrees", pr, (long) fac->num);
            for (long k = 0; k < fac->num; k++) printf(" %ld", (long) nmod_poly_degree(fac->p + k));
            printf(" -> possible proper rational factor degrees remaining %ld\n", nposs);
            fflush(stdout);
            nmod_poly_factor_clear(fac);
        }
    next:
        nmod_poly_clear(f); nmod_poly_clear(g); nmod_poly_clear(d);
    }
    long nposs = 0;
    for (long j = 1; j < n; j++) if (poss[j]) nposs++;
    printf("primes used %ld (skipped %ld); possible proper factor degrees remaining %ld\n", used, skipped, nposs);
    /* residue point */
    {
        nmod_poly_t f, d; nmod_poly_init(f, pres); nmod_poly_init(d, pres);
        fmpz_poly_get_nmod_poly(f, F); nmod_poly_derivative(d, f);
        printf("mod %lu: deg F %ld, F(%lu) = %lu, F'(%lu) = %lu\n", pres, (long) nmod_poly_degree(f), ares,
               nmod_poly_evaluate_nmod(f, ares), ares, nmod_poly_evaluate_nmod(d, ares));
        for (int s = 0; s < ns; s++) {
            nmod_poly_t g; nmod_poly_init(g, pres); fmpz_poly_get_nmod_poly(g, small[s]);
            printf("  candidate %d at %lu: %lu\n", s, ares, nmod_poly_evaluate_nmod(g, ares));
            nmod_poly_clear(g);
        }
        nmod_poly_t h, hd; nmod_poly_init(h, pres); nmod_poly_init(hd, pres);
        fmpz_poly_get_nmod_poly(h, H); nmod_poly_derivative(hd, h);
        printf("  H(%lu) = %lu (mod p), deg H mod p %ld\n", ares, nmod_poly_evaluate_nmod(h, ares), (long) nmod_poly_degree(h));
        /* all roots of F mod pres in F_p */
        nmod_poly_t x, xp, gg; nmod_poly_init(x, pres); nmod_poly_init(xp, pres); nmod_poly_init(gg, pres);
        nmod_poly_set_coeff_ui(x, 1, 1);
        nmod_poly_powmod_ui_binexp(xp, x, pres, f);   /* x^p mod f; pres < 2^32 here */
        nmod_poly_sub(xp, xp, x); nmod_poly_gcd(gg, xp, f);
        nmod_poly_factor_t fr; nmod_poly_factor_init(fr); nmod_poly_factor(fr, gg);
        printf("  roots of F in F_p:");
        for (long k = 0; k < fr->num; k++) {
            ulong c0 = nmod_poly_get_coeff_ui(fr->p + k, 0); ulong r = c0 ? pres - c0 : 0;
            printf(" %lu", r);
        }
        printf("\n");
    }
    if (full) {
        fflush(stdout);
        fmpz_poly_factor_t fz; fmpz_poly_factor_init(fz);
        fmpz_poly_factor(fz, H);
        printf("FLINT fmpz_poly_factor(H): content "); fmpz_print(&fz->c); printf(", %ld factors:", (long) fz->num);
        for (long k = 0; k < fz->num; k++) printf(" (deg %ld, mult %ld)", (long) fmpz_poly_degree(fz->p + k), (long) fz->exp[k]);
        printf("\n");
        for (long k = 0; k < fz->num; k++) if (fmpz_poly_degree(fz->p + k) <= 30) {
            printf("  factor deg %ld: ", (long) fmpz_poly_degree(fz->p + k));
            fmpz_poly_print(fz->p + k); printf("\n");
        }
        fmpz_poly_factor_clear(fz);
    }
    return 0;
}
