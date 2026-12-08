// openN.cpp: exhaustive enumeration of all openings (first s stages) of type N with prescribed orders, over F_P.
// Own program for the check of Theorem 2 of dirk/lower2/NOTES.md.  Nothing from open.cpp is used.
// Model.  r_i: a row ending at stage i, orthogonal to F_(o_i).  In the basis r_1..r_s the matrices A, D are lower triangular:
//   r_iA = ka_i r_i + sum al_il r_l,  r_iD = la_i r_i + sum be_il r_l,  l < i, o_l >= o_i-1.
// m_j(r) = r D^j z/j!:  (j+1) m_(j+1)(r) = m_j(rD) for all j >= 0 (definition), and m_(j+1)(r) = m_j(rA) for 0 <= j <= o_i-1
// (r_i is orthogonal to (j+1)AD^j z - D^(j+1) z).  By induction these are exactly the conditions r_i _|_ F_(o_i).
// For given (ka_i, la_i) they are linear in (m_0, al, be).  All solutions are taken, modulo r_i -> r_i + c r_l (o_l >= o_i) and
// scaling.  D diagonalizable, no origin row (uA = uD = 0), and the words w z span everything (fewest stages) are tested at each stage.
// Scaling of t: the first stage has order >= 1, so ka_1 = la_1 = c != 0, and c = 1.
// Z8ROWS="i:K ...": impose the zero rule ([D], Lemma 8) on the row of stage i for the moments 1..K (index shifted as in [D]);
// it holds in a method for the row r_1 of each degree with growth by one, and it uses later stages, so it must be imposed here.
// KEEP=n (control runs only): from stage 2 on only about one of n openings is continued, so the run is not exhaustive; it stops after STOP (20) complete ones.
// SEED: start of the random numbers.  PRINT=1: print the complete openings (A, D, z in the basis r_i), for rules.py.
// usage: [KEEP=n] [Z8ROWS="i:K ..."] ./openN P o_1 o_2 ... ;  prints how many openings there are with the first i stages, i = 1..s
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <sstream>
using namespace std;
typedef vector<int> V; typedef vector<V> M;
int P, s; int o[20], inv_[200]; long long cnt[20], tested[20]; int zK[20];
unsigned long long rng = 1; int keep = 1, stop_ = 20; bool prt = getenv("PRINT") != 0; int A[20][20], D[20][20], mo[20][20]; const int MM = 10;
int md(long long x) { x %= P; return x < 0 ? x+P : x; }
// reduced row echelon form, returns pivot columns
V rref(M &a, int nc) { V piv; int r = 0; for (int c = 0; c < nc && r < (int)a.size(); c++) { int p = -1; for (int i = r; i < (int)a.size(); i++) if (a[i][c]) { p = i; break; }
    if (p < 0) continue; swap(a[p], a[r]); int iv = inv_[a[r][c]]; for (int k = 0; k < nc; k++) a[r][k] = a[r][k]*iv%P;
    for (int i = 0; i < (int)a.size(); i++) if (i != r && a[i][c]) { int f = a[i][c]; for (int k = 0; k < nc; k++) a[i][k] = md(a[i][k]-f*a[r][k]); } piv.push_back(c); r++; } a.resize(r); return piv; }
M nullsp(M a, int nc) { V piv = rref(a, nc); vector<char> isp(nc, 0); for (int c : piv) isp[c] = 1; M out; for (int c = 0; c < nc; c++) if (!isp[c]) { V v(nc, 0); v[c] = 1; for (int i = 0; i < (int)piv.size(); i++) v[piv[i]] = md(-a[i][c]); out.push_back(v); } return out; }
// right eigenvectors of D (first n stages) for eigenvalue la
M reig(int n, int la) { M a(n, V(n, 0)); for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) a[i][k] = md(D[i][k]-(i == k ? la : 0)); return nullsp(a, n); }
bool good(int n) { // no origin row; words span
    M a; for (int k = 0; k < n; k++) { V x(n), y(n); for (int i = 0; i < n; i++) { x[i] = A[i][k]; y[i] = D[i][k]; } a.push_back(x); a.push_back(y); }
    if (!nullsp(a, n).empty()) return false;
    M sp; V z(n); for (int i = 0; i < n; i++) z[i] = mo[i][0]; sp.push_back(z); size_t old = 0;
    rref(sp, n);
    while (sp.size() != old) { old = sp.size(); M t = sp; for (auto &v : sp) { V x(n, 0), y(n, 0); for (int i = 0; i < n; i++) for (int k = 0; k <= i; k++) { x[i] = (x[i]+A[i][k]*v[k])%P; y[i] = (y[i]+D[i][k]*v[k])%P; } t.push_back(x); t.push_back(y); } rref(t, n); sp = t; }
    return (int)sp.size() == n; }
void go(int i); void report();
void take(int i, int ka, int la, const V &idx, const V &u) {
    int q = idx.size(); for (int k = 0; k < 20; k++) A[i][k] = D[i][k] = 0;
    A[i][i] = ka; D[i][i] = la; for (int t = 0; t < q; t++) { A[i][idx[t]] = u[1+t]; D[i][idx[t]] = u[1+q+t]; }
    mo[i][0] = u[0]; for (int j = 0; j < MM; j++) { long long x = 0; for (int l = 0; l <= i; l++) x += D[i][l]*mo[l][j]; mo[i][j+1] = md(x)*inv_[j+1]%P; }
    for (int j = 0; j < o[i]; j++) { long long x = 0; for (int l = 0; l <= i; l++) x += A[i][l]*mo[l][j]; if (md(x) != mo[i][j+1]) { puts("BUG"); exit(1); } }
    if (zK[i]) { int run = 0; for (int j = 0; j < zK[i]; j++) { run = mo[i][j] ? 0 : run+1; if (run == 3) return; } }
    tested[i]++; if (!good(i+1)) return; cnt[i]++; if (prt && i+1 == s) { printf("OPEN %d %d", P, s); for (int a = 0; a < s; a++) for (int c = 0; c < s; c++) printf(" %d", A[a][c]); for (int a = 0; a < s; a++) for (int c = 0; c < s; c++) printf(" %d", D[a][c]); for (int a = 0; a < s; a++) printf(" %d", mo[a][0]); puts(""); }
    if (keep > 1 && i+1 == s && cnt[i] >= stop_) { report(); printf("  stopped after %d complete openings\n", stop_); exit(0); } if (keep > 1 && i >= 1 && i+1 < s && (rng = rng*6364136223846793005ULL+1442695040888963407ULL, (rng >> 33)%keep)) return; go(i+1); }
void go(int i) {
    if (i == s) return;
    V idx; for (int l = 0; l < i; l++) if (o[l] >= o[i]-1) idx.push_back(l); int q = idx.size(), nc = 1+2*q;
    for (int la = 0; la < P; la++) { M eig = reig(i, la);
      for (int ka = 0; ka < P; ka++) {
        // m_j(r_i) as linear forms in u = (m_0, al, be)
        M f(MM+1, V(nc, 0)); f[0][0] = 1;
        for (int j = 0; j < MM; j++) { for (int c = 0; c < nc; c++) f[j+1][c] = la*f[j][c]%P; for (int t = 0; t < q; t++) f[j+1][1+q+t] = (f[j+1][1+q+t]+mo[idx[t]][j])%P; for (int c = 0; c < nc; c++) f[j+1][c] = f[j+1][c]*inv_[j+1]%P; }
        M eq; for (int j = 0; j < o[i]; j++) { V e(nc); for (int c = 0; c < nc; c++) e[c] = md(f[j+1][c]-ka*f[j][c]); for (int t = 0; t < q; t++) e[1+t] = md(e[1+t]-mo[idx[t]][j]); eq.push_back(e); }
        for (auto &v : eig) { V e(nc, 0); for (int t = 0; t < q; t++) e[1+q+t] = v[idx[t]]; eq.push_back(e); }     // D diagonalizable
        M S = nullsp(eq, nc); if (S.empty()) continue;
        M T; for (int t = 0; t < q; t++) { int l = idx[t]; if (o[l] < o[i]) continue; V e(nc, 0); e[0] = mo[l][0]; for (int t2 = 0; t2 < q; t2++) { e[1+t2] = md(A[l][idx[t2]]-(idx[t2] == l ? ka : 0)); e[1+q+t2] = md(D[l][idx[t2]]-(idx[t2] == l ? la : 0)); } T.push_back(e); }
        V pT = rref(T, nc); M R; for (auto &v : S) { V w = v; for (size_t a = 0; a < pT.size(); a++) { int c = w[pT[a]]; if (c) for (int k = 0; k < nc; k++) w[k] = md(w[k]-c*T[a][k]); } R.push_back(w); } rref(R, nc);
        int d = R.size(); if (!d) continue;
        // projective points of the span of R
        for (int lead = 0; lead < d; lead++) { long long tot = 1; for (int k = lead+1; k < d; k++) tot *= P;
            for (long long c = 0; c < tot; c++) { V u = R[lead]; long long x = c; for (int k = lead+1; k < d; k++) { int f2 = x%P; x /= P; if (f2) for (int a = 0; a < nc; a++) u[a] = (u[a]+f2*R[k][a])%P; } take(i, ka, la, idx, u); } }
      } } }
int main(int ac, char **av) {
    P = atoi(av[1]); s = ac-2; for (int i = 0; i < s; i++) o[i] = atoi(av[2+i]);
    inv_[1] = 1; for (int a = 2; a < P; a++) for (int b = 1; b < P; b++) if (a*b%P == 1) inv_[a] = b;
    if (getenv("Z8ROWS")) { stringstream ss(getenv("Z8ROWS")); string t; while (ss >> t) { int a, b; if (sscanf(t.c_str(), "%d:%d", &a, &b) == 2) zK[a-1] = b; } }
    if (getenv("KEEP")) { keep = atoi(getenv("KEEP")); if (getenv("STOP")) stop_ = atoi(getenv("STOP")); printf("sample, KEEP = %d: ", keep); }
    if (getenv("SEED")) rng = 7919ULL*atoi(getenv("SEED"))+1;
    A[0][0] = D[0][0] = 1; mo[0][0] = 1; for (int j = 0; j < MM; j++) mo[0][j+1] = mo[0][j]*inv_[j+1]%P; cnt[0] = 1; go(1);
    report(); }
void report() {
    printf("P = %d, orders", P); for (int i = 0; i < s; i++) printf(" >=%d", o[i]); printf("%s%s\n  openings with i stages:", getenv("Z8ROWS") ? ", zero rule for rows " : "", getenv("Z8ROWS") ? getenv("Z8ROWS") : "");
    for (int i = 0; i < s; i++) printf(" %lld", cnt[i]); puts(""); }
