/* gamma of the 7-stage example, floating point: each P_n is multilinear, so its minimum on [0,delta]^28 is attained at a vertex.
   Complete enumeration of the vertices (stage j occurs in cell m only for j <= 7-m: 28 variables), by the product formula
   P_n = r_n R_n 1, r_1 = b D_0 R_0, r_{n+1} = r_n A D_n R_n, with R = (I+AD)^{-1}.
   Build and run: clang -O2 -o gamma_vertices gamma_vertices.c && ./gamma_vertices 0.16 0.17 ... */
#include <stdio.h>
#include <stdlib.h>
#define S 7
static double A[S][S], b[S], d, mn[S+1]; static long cnt;
static double M[128][S][S], w[128][S];      /* M = A D R, w = R 1 */
static void rec(int n, const double *r){    /* r = r_n, zero beyond stage 7-n+1 */
  int k = S-n, any = 0; for (int i = 0; i < S; i++) any |= r[i] != 0; if (!any) return;
  for (int v = 0; v < (1<<k); v++){
    double s = 0; for (int i = 0; i <= k && i < S; i++) s += r[i]*w[v][i]; cnt++;
    if (s < mn[n]) mn[n] = s;
    if (n < S && v){ double q[S] = {0}; for (int i = 0; i <= k && i < S; i++) if (r[i] != 0) for (int j = 0; j < i; j++) q[j] += r[i]*M[v][i][j]; rec(n+1, q); }
  }
}
int main(int c, char **a){
  static const double L[7][6] = {{0},{2./5},{3./20,1./20},{3./100,9./25,1./100},
   {19148622237./923256002500.,40784946147./923256002500.,7967552929./230814000625.,6098707818./9232560025.},
   {1260007818446049./8448161725276000.,101570021559281./444640090804000.,65613534986003./622496127125600.,12499703205023./166740034051500.,30942601./96079200.},
   {1768509446121./186497712505000.,708632130943./93248856252500.,74232527222343./186497712505000.,13878577234./932488562525.,1./200,1./200}};
  static const double B[7] = {4511./55176,0,215./1071,0,3875./38304,37625./148104,12625./34848};
  for (int i = 0; i < S; i++){ b[i] = B[i]; for (int j = 0; j < i; j++) A[i][j] = L[i][j]; }
  for (int t = 1; t < c; t++){
    d = atof(a[t]); cnt = 0;
    for (int v = 0; v < 128; v++){            /* AD R = X: X (I+AD) = AD ; w: (I+AD) w = 1 */
      for (int i = 0; i < S; i++){ w[v][i] = 1; for (int j = 0; j < i; j++) if (v>>j&1) w[v][i] -= A[i][j]*d*w[v][j]; }
      for (int i = 0; i < S; i++) for (int j = S-1; j >= 0; j--){ double x = 0;
        if (j < i && (v>>j&1)){ x = A[i][j]; for (int l = j+1; l < i; l++) x -= M[v][i][l]*A[l][j]; x *= d; } M[v][i][j] = x; } }
    for (int n = 0; n <= S; n++) mn[n] = 1e9;
    for (int v = 1; v < 128; v++){ double r[S] = {0}, s = 0;   /* r (I+AD) = b D */
      for (int j = S-1; j >= 0; j--) if (v>>j&1){ double x = b[j]; for (int l = j+1; l < S; l++) x -= r[l]*A[l][j]; r[j] = x*d; }
      for (int j = 0; j < S; j++) s += r[j]; if (1-s < mn[0]) mn[0] = 1-s; rec(1, r); }
    printf("delta %.6f vertices %ld min P_0..P_7:", d, cnt); for (int n = 0; n <= S; n++) printf(" %.2e", mn[n]); printf("\n"); fflush(stdout);
  }
}
