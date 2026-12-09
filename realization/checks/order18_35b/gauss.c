/* gauss.c: sparse Gaussian elimination modulo a prime p < 2^31 (own code for the check of order 18 with 35 stages).
   cc -O3 -shared -o gauss.so gauss.c
   Rows are given as CSR with columns sorted increasingly (column number = elimination order).
   Pass 1: for each leading column the shortest row becomes a pivot without any arithmetic.  Pass 2: the other rows are reduced with a dense accumulator.
   Stops when `want` pivots are found (want < 0: all rows are reduced).  Then kernel(): the null space, stored sparsely. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef uint32_t u32; typedef uint64_t u64; typedef int64_t i64;
static int n_; static u32 p_; static int **pi_; static u32 **pv_; static int *pl_; static i64 fill_;
static u32 inv(u32 a, u32 p) { i64 t = 0, u = 1, r = p, s = a; while (s) { i64 q = r/s, x; x = t-q*u; t = u; u = x; x = r-q*s; r = s; s = x; } return t < 0 ? t+p : t; }
void clear_(void) { if (pi_) for (int j = 0; j < n_; j++) { free(pi_[j]); free(pv_[j]); } free(pi_); free(pv_); free(pl_); pi_ = 0; pv_ = 0; pl_ = 0; fill_ = 0; }
i64 fill(void) { return fill_; }
static void store(int c, int len, const int *idx, const u32 *val) {           /* val[0] is made 1 */
    u32 v = inv(val[0], p_); pi_[c] = malloc(len*sizeof(int)); pv_[c] = malloc(len*sizeof(u32)); pl_[c] = len; fill_ += len;
    for (int k = 0; k < len; k++) { pi_[c][k] = idx[k]; pv_[c][k] = (u64)val[k]*v%p_; } }
/* pivrow[c] = number of the input row that gave the pivot in column c, or -1.  Returns the rank found. */
int eliminate(int m, int n, const i64 *ptr, const int *col, const i64 *valz, u32 p, int want, i64 maxfill, int *pivrow) {
    clear_(); n_ = n; p_ = p; pi_ = calloc(n, sizeof(int*)); pv_ = calloc(n, sizeof(u32*)); pl_ = calloc(n, sizeof(int));
    int *ti = malloc(n*sizeof(int)); u32 *tv = malloc(n*sizeof(u32)); u64 *acc = calloc(n, sizeof(u64)); int rank = 0;
    char *used = calloc(m, 1); for (int c = 0; c < n; c++) pivrow[c] = -1;
    #define MODP(z) ((u32)((((z)%(i64)p)+(i64)p)%(i64)p))
    for (int r = 0; r < m; r++) { i64 a = ptr[r], b = ptr[r+1]; while (a < b && MODP(valz[a]) == 0) a++; if (a == b) { used[r] = 1; continue; }
        int c = col[a]; if (pivrow[c] < 0 || ptr[r+1]-ptr[r] < ptr[pivrow[c]+1]-ptr[pivrow[c]]) pivrow[c] = r; }
    for (int c = 0; c < n; c++) if (pivrow[c] >= 0) { int r = pivrow[c], l = 0; used[r] = 1; rank++;
        for (i64 a = ptr[r]; a < ptr[r+1]; a++) { u32 v = MODP(valz[a]); if (v) { ti[l] = col[a]; tv[l++] = v; } } store(c, l, ti, tv); }
    for (int r = 0; r < m && (want < 0 || rank < want); r++) { if (used[r]) continue;
        int lo = n; for (i64 a = ptr[r]; a < ptr[r+1]; a++) { acc[col[a]] = MODP(valz[a]); if (col[a] < lo) lo = col[a]; }
        int l = 0;
        for (int c = lo; c < n; c++) { u64 z = acc[c]; if (!z) continue; z %= p; acc[c] = 0; if (!z) continue;
            if (pi_[c]) { u64 f = p-z; int *I = pi_[c]; u32 *V = pv_[c]; int L = pl_[c];
                for (int k = 1; k < L; k++) { u64 w = acc[I[k]]+f*V[k]; acc[I[k]] = w >= (1ull<<63) ? w%p : w; } }
            else { ti[l] = c; tv[l++] = z; } }
        if (l) { store(ti[0], l, ti, tv); pivrow[ti[0]] = r; rank++; if (fill_ > maxfill) { rank = -rank; break; } } }
    free(ti); free(tv); free(acc); free(used); return rank; }
/* null space: free columns numbered 0..k-1 in increasing order; output triples (column, number of the vector, value); returns their number (or -1 if cap is too small) */
i64 kernel(i64 cap, int *oc, int *ov, u32 *ox) {
    int n = n_, k = 0; i64 cnt = 0; i64 *s = malloc((n+1)*sizeof(i64)), *e = malloc((n+1)*sizeof(i64)); int *fr = malloc(n*sizeof(int));
    for (int c = 0; c < n; c++) fr[c] = pi_[c] ? -1 : k++;
    u64 *acc = calloc(k+1, sizeof(u64)); 
    for (int c = n-1; c >= 0; c--) { s[c] = cnt;
        if (fr[c] >= 0) { if (cnt+1 > cap) return -1; oc[cnt] = c; ov[cnt] = fr[c]; ox[cnt++] = 1; }
        else { int any = 0; for (int q = 1; q < pl_[c]; q++) { int j = pi_[c][q]; u64 f = p_-pv_[c][q]; for (i64 a = s[j]; a < e[j]; a++) { any = 1; u64 w = acc[ov[a]]+f*ox[a]; acc[ov[a]] = w >= (1ull<<63) ? w%p_ : w; } }
            if (any) for (int v = 0; v < k; v++) if (acc[v]) { u32 x = acc[v]%p_; acc[v] = 0; if (x) { if (cnt+1 > cap) return -1; oc[cnt] = c; ov[cnt] = v; ox[cnt++] = x; } } }
        e[c] = cnt; }
    free(s); free(e); free(fr); free(acc); return cnt; }
