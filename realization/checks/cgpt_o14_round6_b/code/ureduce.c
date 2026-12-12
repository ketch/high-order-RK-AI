/* Checker B, round 6 (own code): read an identity file (line 1: H ascending in a; lines 2..55: U_j ascending
   in a, j = 0..53 the power of D) from stdin; print its shape (number of lines, entries per line, degree of
   H, largest a-degree with a nonzero U coefficient, largest D-power with a nonzero row) and write the
   reductions modulo each prime given on the command line to OUTPREFIX_p.txt (same layout).
   usage: zcat X.identity.gz | ureduce OUTPREFIX p1 [p2 ...] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/fmpz.h>

int main(int argc, char **argv)
{
    int np = argc - 2;
    ulong pr[16]; FILE *out[16];
    for (int k = 0; k < np; k++) {
        pr[k] = strtoul(argv[k + 2], NULL, 10);
        char name[4096]; snprintf(name, sizeof name, "%s_%lu.txt", argv[1], pr[k]);
        out[k] = fopen(name, "w");
        if (!out[k]) { fprintf(stderr, "cannot open %s\n", name); return 2; }
    }
    static char tok[1 << 17];
    fmpz_t c; fmpz_init(c);
    long line = 0, ntok = 0, lastnz = -1, k = 0, maxbits = 0;
    long degH = -1, maxU = -1, lastrow = -1, widthH = -1, widthU = -1, widthbad = 0;
    int ch;
    while (1) {
        ch = getchar();
        if (ch == EOF || ch == '\n' || ch == ' ') {
            if (k > 0) {
                tok[k] = 0;
                if (fmpz_set_str(c, tok, 10)) { fprintf(stderr, "bad token\n"); return 2; }
                if (!fmpz_is_zero(c)) lastnz = ntok;
                long b = fmpz_bits(c); if (b > maxbits) maxbits = b;
                for (int q = 0; q < np; q++) fprintf(out[q], ntok ? " %lu" : "%lu", fmpz_fdiv_ui(c, pr[q]));
                ntok++; k = 0;
            }
            if (ch == '\n' || (ch == EOF && ntok > 0)) {
                if (line == 0) { degH = lastnz; widthH = ntok; }
                else {
                    if (widthU < 0) widthU = ntok; else if (widthU != ntok) widthbad++;
                    if (lastnz > maxU) maxU = lastnz;
                    if (lastnz >= 0) lastrow = line - 1;
                }
                for (int q = 0; q < np; q++) fprintf(out[q], "\n");
                line++; ntok = 0; lastnz = -1;
            }
            if (ch == EOF) break;
        } else {
            if (k >= (1 << 17) - 1) { fprintf(stderr, "token too long\n"); return 2; }
            tok[k++] = (char) ch;
        }
    }
    for (int q = 0; q < np; q++) fclose(out[q]);
    printf("lines %ld; H entries %ld, deg H %ld; U rows %ld, entries per U row %ld (rows of other width %ld), "
           "largest a-degree with a nonzero U coefficient %ld, largest D-power with a nonzero row %ld; max bits %ld\n",
           line, widthH, degH, line - 1, widthU, widthbad, maxU, lastrow, maxbits);
    return 0;
}
