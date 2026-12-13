/* Isolate all complex roots of a polynomial with complex decimal coefficients (FLINT/Arb, validated).
   Check A of ChatGPT's round 8.
   usage: cpolyroots COEFFS PREC MAXITER DIGITS > roots.txt
   COEFFS: first line the degree n, then n+1 lines "re im" (ascending powers).
   Output: one line per root "re im" (midpoints), then "isolated N prec P" (or "failed"). */
#include <stdio.h>
#include <stdlib.h>
#include <flint/acb_poly.h>

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage\n"); return 2; }
    FILE *fp = fopen(argv[1], "r");
    if (!fp) return 2;
    long n;
    if (fscanf(fp, "%ld", &n) != 1) return 2;
    char **re = malloc(sizeof(char *) * (n + 1)), **im = malloc(sizeof(char *) * (n + 1));
    for (long i = 0; i <= n; i++) {
        re[i] = malloc(20000); im[i] = malloc(20000);
        if (fscanf(fp, "%19999s %19999s", re[i], im[i]) != 2) return 2;
    }
    fclose(fp);
    slong prec = atol(argv[2]), maxiter = atol(argv[3]), digits = atol(argv[4]);
    acb_ptr roots = _acb_vec_init(n), init = _acb_vec_init(n);
    int first = 1;
    for (int attempt = 0; attempt < 6; attempt++, prec *= 2) {
        acb_poly_t P; acb_poly_init(P); acb_t v; acb_init(v);
        for (long i = 0; i <= n; i++) {
            arb_set_str(acb_realref(v), re[i], prec + 64);
            arb_set_str(acb_imagref(v), im[i], prec + 64);
            acb_poly_set_coeff_acb(P, i, v);
        }
        if (acb_poly_degree(P) != n) { fprintf(stderr, "degree drop\n"); return 1; }
        if (!first) _acb_vec_set(init, roots, n);
        slong it = acb_poly_find_roots(roots, P, first ? NULL : init, maxiter, prec);
        slong iso = _acb_poly_validate_roots(roots, P->coeffs, P->length, prec);
        fprintf(stderr, "prec %ld iterations %ld isolated %ld\n", prec, it, iso);
        first = 0;
        if (iso == n) {
            for (long i = 0; i < n; i++) {
                arb_printn(acb_realref(roots + i), digits, ARB_STR_NO_RADIUS); printf(" ");
                arb_printn(acb_imagref(roots + i), digits, ARB_STR_NO_RADIUS); printf("\n");
            }
            printf("isolated %ld prec %ld\n", n, prec);
            return 0;
        }
        acb_poly_clear(P); acb_clear(v);
    }
    printf("failed\n");
    return 1;
}
