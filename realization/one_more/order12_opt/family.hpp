// Explicit Runge-Kutta methods with 19 stages and order 12: fast evaluation of the three-parameter families.
// Port of checks/one_more_order12_nonlinear/halves.py and certify.py (notation as there) to floating point,
// with the linear problem reduced from 9 to 5 unknowns (NOTES.md, Section 2).  T = double, long double or __float128.
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
#include <string>
typedef __float128 quad; typedef long double ld;
template<class T> inline T ab(T x) { return x < 0 ? -x : x; }
struct Fail : std::runtime_error { using std::runtime_error::runtime_error; };
template<class T> inline bool fin(T x) { double d = (double)x; return std::isfinite(d); }
// ---------- polynomials ----------
template<class T> struct P { int n; T a[12]; P(int n_ = 1) : n(n_) { for (T &x : a) x = 0; } P(std::initializer_list<T> l) : P((int)l.size()) { int i = 0; for (T x : l) a[i++] = x; } };
template<class T> P<T> mul(const P<T> &f, const P<T> &g) { P<T> r(f.n+g.n-1); if (r.n > 12) throw Fail("degree"); for (int i = 0; i < f.n; i++) for (int j = 0; j < g.n; j++) r.a[i+j] += f.a[i]*g.a[j]; return r; }
template<class T> P<T> J(const P<T> &f) { P<T> r(f.n+1); if (r.n > 12) throw Fail("degree"); for (int i = 0; i < f.n; i++) r.a[i+1] = f.a[i]/(i+1); return r; }
template<class T> P<T> sh(const P<T> &f, T x) { return mul(P<T>{-x, T(1)}, f); }
template<class T> P<T> lin(T a, const P<T> &f, T b, const P<T> &g) { P<T> r(std::max(f.n, g.n)); for (int i = 0; i < r.n; i++) r.a[i] = a*f.a[i]+b*g.a[i]; return r; }
template<class T> T ev(const P<T> &f, T x) { T r = 0; for (int i = f.n-1; i >= 0; i--) r = r*x+f.a[i]; return r; }
template<class T> struct Tables { T beta[12][12]; P<T> tL; Tables() : tL(7) {
    T f[26]; f[0] = 1; for (int i = 1; i < 26; i++) f[i] = f[i-1]*i;
    for (int i = 0; i < 12; i++) for (int j = 0; j < 12; j++) beta[i][j] = f[i]*f[j]/f[i+j+1];
    for (int k = 1; k <= 6; k++) tL.a[k] = ((k%2) ? -1 : 1)*f[6+k]/(f[k]*f[k]*f[6-k])*k; } };
template<class T> const Tables<T> &tab() { static const Tables<T> t; return t; }
template<class T> T pair_(const P<T> &g, const P<T> &f) { T s = 0; for (int i = 0; i < g.n; i++) for (int j = 0; j < f.n; j++) s += g.a[i]*f.a[j]*tab<T>().beta[i][j]; return s; }
// ---------- linear algebra: Gauss-Jordan, partial pivoting with row scaling ----------
template<class T, int NN, int RR> void solve(T (&M)[NN][RR], int n, int w) {
    for (int i = 0; i < n; i++) { T s = 0; for (int j = 0; j < n; j++) s = std::max(s, ab(M[i][j])); if (!(s > 0)) throw Fail("zero row"); for (int j = 0; j < w; j++) M[i][j] /= s; }
    for (int c = 0; c < n; c++) { int k = c; for (int i = c+1; i < n; i++) if (ab(M[i][c]) > ab(M[k][c])) k = i;
        if (!(ab(M[k][c]) > T(1e-30)) ) throw Fail("singular"); if (k != c) for (int j = 0; j < w; j++) std::swap(M[k][j], M[c][j]);
        T p = 1/M[c][c]; for (int j = c+1; j < w; j++) M[c][j] *= p;
        for (int i = 0; i < n; i++) if (i != c) { T q = M[i][c]; if (q == 0) continue; for (int j = c+1; j < w; j++) M[i][j] -= q*M[c][j]; } } }
template<class T> struct Fn { T m[7]; };                                                 // moments 0..6
template<class T> T ap(const Fn<T> &nu, const P<T> &f) { T s = 0; for (int i = 0; i < f.n; i++) { if (i > 6) { if (f.a[i] != 0) throw Fail("ap"); } else s += nu.m[i]*f.a[i]; } return s; }
template<class T> Fn<T> functional(std::vector<P<T>> kill, std::vector<std::pair<int, T>> fixed, int n = 6) {
    T M[6][7]; int fr[6], m = 0; for (int k = 1; k <= n; k++) { bool f = false; for (auto &p : fixed) f |= p.first == k; if (!f) fr[m++] = k; }
    if (m != (int)kill.size()) throw Fail("functional");
    for (int i = 0; i < m; i++) { for (int j = 0; j < m; j++) M[i][j] = kill[i].a[fr[j]]; T s = 0; for (auto &p : fixed) s -= kill[i].a[p.first]*p.second; M[i][m] = s; }
    solve(M, m, m+1); Fn<T> nu; for (T &x : nu.m) x = 0; for (auto &p : fixed) nu.m[p.first] = p.second; for (int j = 0; j < m; j++) nu.m[fr[j]] = M[j][m]; return nu; }
template<class T> void qq(T a, P<T> &q, P<T> &q2, P<T> &qd) { q = P<T>{0, -a, 1}; q2 = mul(q, q); qd = mul(q, P<T>{-a, 2}); }
// ---------- middle equations: 5 equations for (a, x6, x8, x9, x10) ----------
template<class T> struct Mid { T a, x6, x8, x9, x10, t7, t8; Fn<T> nu9, nu10; P<T> f5; T E[5]; T d, ka, p0; T h8, rho, sig; };
template<class T> Mid<T> middle(T a, T x6, T x8, T x9, T x10) {
    Mid<T> R; R.a = a; R.x6 = x6; R.x8 = x8; R.x9 = x9; R.x10 = x10; P<T> q, q2, qd; qq(a, q, q2, qd); P<T> Jq2 = J(q2); T w = ev(Jq2, a);
    R.t7 = ev(Jq2, x6)/w; T qx = ev(q, x8); R.t8 = (ev(Jq2, x8)-(x8-x6)*qx*qx)/w;
    P<T> N = mul(mul(P<T>{0, 1}, P<T>{-a, 1}), mul(P<T>{-x6, 1}, P<T>{-x8, 1})), l(1);
    T xs[3][3] = {{a, x6, x8}, {x6, a, x8}, {x8, a, x6}}, vs[3] = {T(1), R.t7, R.t8};
    for (int i = 0; i < 3; i++) { P<T> p = mul(P<T>{0, 1}, mul(P<T>{-xs[i][1], 1}, P<T>{-xs[i][2], 1})); l = lin(T(1), l, vs[i]/ev(p, xs[i][0]), p); }
    P<T> V[3] = {N, mul(P<T>{0, 1}, N), l}; const P<T> &tL = tab<T>().tL;
    R.nu9 = functional<T>({J(V[0]), J(V[1]), J(V[2]), sh(V[0], x9), sh(V[1], x9)}, {{6, T(1)}}); R.E[0] = ap(R.nu9, sh(V[2], x9));
    T e[3]; for (int i = 0; i < 3; i++) e[i] = ap(R.nu9, V[i]); P<T> f1 = lin(e[2], V[0], -e[0], V[2]), f2 = lin(e[2], V[1], -e[1], V[2]);
    R.nu10 = functional<T>({J(f1), J(f2), sh(f1, x10), sh(f2, x10)}, {{6, T(0)}, {1, T(1)}});
    R.f5 = lin(ap(R.nu10, f2), f1, -ap(R.nu10, f1), f2); T s = 0; for (int i = 0; i < R.f5.n; i++) s = std::max(s, ab(R.f5.a[i])); for (T &x : R.f5.a) x /= s;
    R.E[1] = ap(R.nu9, tL); R.E[2] = ap(R.nu10, tL);
    // phi(g) = int g(1-t) f5(t); p_k = phi(s^(k+1))/(k(k+1)) must be C d^(k-1), k = 2..5, and p_1 = C(1+ka)
    T p[6]; for (int k = 1; k <= 5; k++) { P<T> g(k+2); g.a[k+1] = 1; p[k] = pair_(g, R.f5)/(k*(k+1)); }
    T r0 = p[3]/p[2], r1 = p[4]/p[3], r2 = p[5]/p[4]; R.E[3] = r0-r1; R.E[4] = r1-r2; R.d = r1; R.ka = p[1]*R.d/p[2]-1; R.p0 = pair_(P<T>{0, 1}, R.f5)*R.d/p[2]; return R;   // p0 = phi(s)/C
    }
// dependence on x11 (rational): h8, rho, sig
template<class T> void with_x11(Mid<T> &R, T x11) { T y = 1-x11, d = R.d, ka = R.ka; R.h8 = d*(d-y)/((d-y)-ka*y); R.rho = -(1+ka)/d; P<T> q, q2, qd; qq(d, q, q2, qd);
    auto D2 = [&](const P<T> &f) { T s = 0; for (int i = f.n-1; i >= 2; i--) s = s*d+f.a[i]*i*(i-1); return s+ka*2*f.a[2]; };
    P<T> g = sh(mul(qd, P<T>{1, R.rho}), y); R.sig = -(D2(g)+R.p0*g.a[1])/D2(sh(q2, y)); }
// ---------- halves ----------
template<class T> struct Row { int o; T r[11]; T f[7]; };
template<class T> struct Half { int n; bool generic; T c[11], A[11][11]; std::vector<Row<T>> ann; T g;
    Half(bool gen, T c2, T c3, T c4) : n(5), generic(gen) { for (auto &r : A) for (T &x : r) x = 0; T al = c2/c4, be = c3/c4; g = 6*al*be-4*(al+be)+3; T a32, a42, a43, b2, b3, b4;
        if (gen) { a32 = be*(be-al)/(2*al*(1-2*al)); a42 = (1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*g); a43 = (1-2*al)*(1-al)*(1-be)/(be*(be-al)*g); b2 = (2*be-1)/(12*al*(be-al)*(1-al)); b3 = (1-2*al)/(12*be*(be-al)*(1-be)); b4 = g/(12*(1-al)*(1-be)); }
        else { a32 = 1/(8*al); a42 = -1/(2*al); a43 = 2; b2 = 0; b3 = T(2)/3; b4 = T(1)/6; }
        c[0] = 0; c[1] = c2; c[2] = c3; c[3] = c[4] = c4; A[1][0] = c2; A[2][0] = (be-a32)*c4; A[2][1] = a32*c4; A[3][0] = (1-a42-a43)*c4; A[3][1] = a42*c4; A[3][2] = a43*c4;
        A[4][0] = (1-b2-b3-b4)*c4; A[4][1] = b2*c4; A[4][2] = b3*c4; A[4][3] = b4*c4;
        Row<T> r; auto clr = [&] { for (T &x : r.r) x = 0; for (T &x : r.f) x = 0; };
        clr(); r.o = 99; r.r[0] = 1; r.f[0] = 1; ann.push_back(r); clr(); r.o = 4; r.r[4] = 1; T p = 1; for (int k = 0; k < 7; k++) { r.f[k] = p; p *= c4; } ann.push_back(r);
        r.o = 3; for (int j = 0; j < 11; j++) r.r[j] = A[4][j]; p = c4; for (int k = 0; k < 7; k++) { r.f[k] = p/(k+1); p *= c4; } ann.push_back(r); }
    void comb(int j, const T *target, T *out) { const Row<T> *R[8]; int m = 0; for (auto &r : ann) if (r.o >= j-1) R[m++] = &r; T M[6][7]; if (m > 6) throw Fail("comb");
        for (int k = 0; k < m; k++) { for (int l = 0; l < m; l++) M[k][l] = R[l]->f[k]; M[k][m] = target[k]; } solve(M, m, m+1);
        for (int i = 0; i < 11; i++) { out[i] = 0; for (int l = 0; l < m; l++) out[i] += M[l][m]*R[l]->r[i]; } }
    void add(int j, T x, const Fn<T> &nu, const T *sigma = nullptr) { T sg[11], gg[11], t[7]; if (sigma) for (int i = 0; i < 11; i++) sg[i] = sigma[i]; else { for (int k = 0; k < j; k++) t[k] = nu.m[k+1]-x*nu.m[k]; comb(j, t, sg); }
        for (int k = 0; k < j; k++) t[k] = nu.m[k+1]/(k+1); comb(j, t, gg); T tau[11], z = nu.m[0]; for (int i = 0; i < n; i++) { tau[i] = sg[i] == 0 ? T(0) : sg[i]/(x-c[i]); z += tau[i]; }
        for (int i = 0; i < n; i++) { T s = gg[i]; for (int k = i+1; k < n; k++) s += tau[k]*A[k][i]; A[n][i] = s/z; } c[n] = x;
        Row<T> r; r.o = j; for (T &v : r.r) v = 0; for (int i = 0; i < n; i++) r.r[i] = -tau[i]; r.r[n] = z; for (int k = 0; k < 7; k++) r.f[k] = nu.m[k]; ann.push_back(r); n++; } };
template<class T> Fn<T> nu6(T a, T x) { Fn<T> f; f.m[0] = 0; f.m[1] = 1+(a-x)/x; T p = a; for (int m = 2; m <= 6; m++) { f.m[m] = m*p; p *= a; } return f; }
static const int WL[7] = {0, 4, 6, 7, 8, 9, 10}, ZL[4] = {1, 2, 3, 5};
template<class T> struct LeftH { Half<T> H; T t[11]; T x11; T Vinv[7][14]; };
template<class T> LeftH<T> left_half(const Mid<T> &m, T c2, T x11) {
    LeftH<T> L{Half<T>(false, c2, m.a/2, m.a), {}, x11, {}}; Half<T> &H = L.H; H.add(4, m.x6, nu6(m.a, m.x6));
    for (int k = 0; k < 2; k++) { T y = k ? m.x8 : m.x6, t = k ? m.t8 : m.t7; Fn<T> f; T p = 1, r = 1; for (int i = 0; i < 7; i++) { f.m[i] = p-t*r; p *= y; r *= m.a; } T s[11] = {}; s[4] = t*(y-m.a); H.add(5, y, f, s); }
    Fn<T> n11 = functional<T>({J(m.f5), sh(m.f5, x11), tab<T>().tL}, {{6, T(0)}, {1, T(0)}, {3, T(1)}}); H.add(6, m.x9, m.nu9); H.add(6, m.x10, m.nu10); H.add(6, x11, n11);
    for (T &x : L.t) x = 0; L.t[4] = 1; for (int i = 4; i <= 8; i++) { auto &r = H.ann[i].r; int n = i+2; T s = 0; for (int j = 0; j < n; j++) s += r[j]*L.t[j]; L.t[n] = -s/r[n]; }
    for (auto &r : L.Vinv) for (T &x : r) x = 0; for (int j = 0; j < 7; j++) { T p = 1; for (int k = 0; k < 6; k++) { L.Vinv[k][j] = p; p *= H.c[WL[j]]; } L.Vinv[6][j] = L.t[WL[j]]; } 
    for (int i = 0; i < 7; i++) L.Vinv[i][7+i] = 1; solve(L.Vinv, 7, 14); return L; }     // note: rows scaled, the inverse is still correct (right side scaled too)
template<class T> Half<T> right_half(const Mid<T> &m, T r2, T r3, T h6) { T d = m.d, h7 = (d-h6)/(1+m.rho*h6), kap = h6*h7*m.sig-2*m.h8+d; Half<T> R(true, r2*d, r3*d, d); R.add(4, h6, nu6(d, h6));
    P<T> q, q2, qd; qq(d, q, q2, qd); P<T> G7 = sh(sh(qd, h6), h7), G8 = lin(T(1), G7, kap, q2);
    Fn<T> n7 = functional<T>({J(q2), q2, mul(P<T>{0, 1}, q2), G7}, {{5, T(1)}}, 5), n8 = functional<T>({J(q2), sh(q2, m.h8), G8}, {{5, T(0)}, {2, T(1)}}, 5); R.add(5, h7, n7); R.add(5, m.h8, n8); return R; }
template<class T> struct Join { T rho[8][11], eta[8], tr[8], y[8], b1[11]; P<T> f[8]; };
template<class T> Join<T> join(const LeftH<T> &L, const Half<T> &R) { Join<T> S; T M[3][11]; const Row<T> *rw[3] = {&R.ann[0], &R.ann[4], &R.ann[5]}; int ks[3] = {0, 4, 5};
    for (int i = 0; i < 3; i++) { for (int k = 0; k < 3; k++) M[i][k] = rw[i]->f[ks[k]]; for (int j = 0; j < 8; j++) M[i][3+j] = rw[i]->r[j]; } solve(M, 3, 11);
    P<T> u0(6); u0.a[0] = 1; const auto &be = tab<T>().beta; T G[7][9];
    for (int i = 0; i < 8; i++) { S.f[i] = P<T>(6); S.f[i].a[0] = M[0][3+i]; S.f[i].a[4] = M[1][3+i]; S.f[i].a[5] = M[2][3+i]; for (int k = 0; k < 6; k++) u0.a[k] -= S.f[i].a[k]; S.y[i] = 1-R.c[i]; }
    auto mom = [&](const P<T> &f, int k) { return f.a[0]*be[0][k]+f.a[4]*be[4][k]+f.a[5]*be[5][k]; }; T rhs[7][9];
    for (int k = 0; k < 6; k++) { for (int i = 0; i < 8; i++) rhs[k][i] = mom(S.f[i], k+1)-S.y[i]*mom(S.f[i], k); rhs[k][8] = mom(u0, k); } for (int i = 0; i < 9; i++) rhs[6][i] = 0;
    for (int a = 0; a < 7; a++) for (int i = 0; i < 9; i++) { T s = 0; for (int k = 0; k < 7; k++) s += L.Vinv[a][7+k]*rhs[k][i]; G[a][i] = s; }
    for (int i = 0; i < 8; i++) { for (T &x : S.rho[i]) x = 0; S.eta[i] = mom(S.f[i], 0); S.tr[i] = 0; for (int a = 0; a < 7; a++) { int j = WL[a]; T r = G[a][i]/(L.H.c[j]-S.y[i]); S.rho[i][j] = r; S.eta[i] -= r; S.tr[i] -= r*L.t[j]; } }
    for (T &x : S.b1) x = 0; for (int a = 0; a < 7; a++) { T s = G[a][8]; for (int i = 0; i < 8; i++) s += S.rho[i][WL[a]]; S.b1[WL[a]] = s; } return S; }
// two equations for (r3, h6): t_19 = 0 and sum b (c - y_4) t^2 = 0 (independent of the mixing parameter th); then th from a linear equation
template<class T> struct NL { T F[2], th, scale; };
template<class T> NL<T> nonlinear(const LeftH<T> &L, const Join<T> &S) { NL<T> r; T s0 = 0, s1 = 0, sc = 0, y4 = S.y[3];
    for (int a = 0; a < 7; a++) { int j = WL[a]; T w = S.b1[j]*L.t[j]*L.t[j]; s0 += w; s1 += w*(L.H.c[j]-y4); sc += ab(w); }
    for (int i = 0; i < 8; i++) if (i != 3 && i != 4) { T w = S.tr[i]*S.tr[i]/S.eta[i]; s0 += w; s1 += w*(S.y[i]-y4); sc += ab(w); }
    T tm = 0; for (int i = 1; i < 8; i++) tm = std::max(tm, ab(S.tr[i])); r.F[0] = S.tr[0]/tm; r.F[1] = s1/sc; r.scale = sc;
    T e4 = S.eta[3], e5 = S.eta[4], t4 = S.tr[3], t5 = S.tr[4], k = t5*t5/e5+s0, u0 = k*e4+t4*t4, u1 = t5*t5/e5*e4-k*e5-2*t4*t5, u = -u0/u1; r.th = u/(1+u); return r; }
template<class T> struct Method { T A[19][19], b[19], c[19]; };
template<class T> Method<T> tableau(const LeftH<T> &L, const Half<T> &R, const Join<T> &S, T th) { Method<T> M; T At[19][19] = {}, bt[19], eta[19]; const int N = 19;
    for (int i = 0; i < 11; i++) { for (int j = 0; j < i; j++) At[i][j] = L.H.A[i][j]; bt[i] = S.b1[i]; eta[i] = 1; M.c[i] = L.H.c[i]; } for (int i = 0; i < 8; i++) { bt[18-i] = 1; eta[18-i] = S.eta[i]; M.c[18-i] = S.y[i]; }
    for (int i = 0; i < 8; i++) { T rA[11], A2[8], rhs[7]; for (int j = 0; j < 11; j++) { rA[j] = 0; for (int k = j+1; k < 11; k++) rA[j] += S.rho[i][k]*L.H.A[k][j]; } for (int j = 0; j < 8; j++) A2[j] = j > i ? R.A[j][i] : T(0);
        T pw[11], py[8]; for (T &x : pw) x = 1; for (T &x : py) x = 1;
        for (int k = 0; k < 6; k++) { T s = 0; const auto &be = tab<T>().beta; for (int l = 0; l < 6; l++) s += S.f[i].a[l]*be[l][k+1]/(k+1);
            for (int j = 0; j < 11; j++) s -= rA[j]*pw[j]; for (int j = 0; j < 8; j++) s -= A2[j]*py[j]*S.eta[j]; for (int j : ZL) s += rA[j]*pw[j]; rhs[k] = s; for (int j = 0; j < 11; j++) pw[j] *= L.H.c[j]; for (int j = 0; j < 8; j++) py[j] *= S.y[j]; }
        T s = 0; for (int j : WL) s -= rA[j]*L.t[j]; for (int j = 0; j < 8; j++) s -= A2[j]*S.tr[j]; rhs[6] = s;
        for (int j = 0; j < 8; j++) At[18-i][18-j] = A2[j]; for (int j : ZL) At[18-i][j] = -rA[j]; for (int a = 0; a < 7; a++) { T v = 0; for (int k = 0; k < 7; k++) v += L.Vinv[a][7+k]*rhs[k]; At[18-i][WL[a]] = v; } }
    const int p4 = 15, p5 = 14; for (int j = 0; j < N; j++) { At[p4][j] -= th/(1-th)*At[p5][j]; At[p5][j] /= 1-th; } for (int i = 0; i < N; i++) At[i][p5] = (1-th)*At[i][p5]+th*At[i][p4];
    T e5 = eta[p5]/(1-th); eta[p4] -= th*e5; eta[p5] = e5;
    for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) M.A[i][j] = j < i ? At[i][j]*eta[j]/eta[i] : T(0); M.b[i] = bt[i]*eta[i]; if (!fin(M.b[i])) throw Fail("nan"); } return M; }
// ---------- Newton's method ----------
template<class T, int n, class F> bool newton(F f, T *x, T h, T tol, int it, T maxstep, T *last = nullptr) { T r[n], r1[n], M[n][n+1]; f(x, r); T nr = 0; for (T v : r) nr += v*v;
    for (int k = 0; k < it; k++) { if (!fin(nr)) return false; for (int j = 0; j < n; j++) { T s = x[j], dx = h*(ab(s)+T(0.1)); x[j] = s+dx; f(x, r1); x[j] = s; for (int i = 0; i < n; i++) M[i][j] = (r1[i]-r[i])/dx; } for (int i = 0; i < n; i++) M[i][n] = -r[i];
        solve(M, n, n+1); T m = 0; for (int i = 0; i < n; i++) m = std::max(m, ab(M[i][n])/(ab(x[i])+T(0.1))); T lam = m > maxstep ? maxstep/m : T(1); bool ok = false; T y[n];
        for (int t = 0; t < 12; t++, lam /= 2) { for (int i = 0; i < n; i++) y[i] = x[i]+lam*M[i][n]; bool g = true; try { f(y, r1); } catch (Fail &) { g = false; } T nn = 0; if (g) for (T v : r1) nn += v*v; if (g && fin(nn) && (nn < nr || (m < 100*tol))) { nr = nn; for (int i = 0; i < n; i++) { x[i] = y[i]; r[i] = r1[i]; } ok = true; break; } }
        if (last) *last = m; if (m < tol) return true; if (!ok) return false; } return false; }
// ---------- trees ----------
struct Trees { struct Nd { int l, r; }; // forest vector w = w[l] * (A w[r]) ; l = -1: factor 1
    std::vector<Nd> nd; std::vector<int> ord; std::vector<double> gam, sig; int first[16]; // rooted trees [forest]: forest index i has order ord[i] (root included)
    std::vector<int> lastTree, mult;
    Trees(int q) { // forests are nondecreasing sequences of trees; forest i <-> tree B+(i)
        nd.push_back({-1, -1}); ord.push_back(1); gam.push_back(1); sig.push_back(1); lastTree.push_back(-1); mult.push_back(0); first[1] = 0; first[2] = 1;
        for (int o = 2; o <= q; o++) { for (int lo = 1; lo < o; lo++) { int tr = o-lo; for (int f = first[lo]; f < first[lo+1]; f++) for (int t = first[tr]; t < first[tr+1]; t++) if (t >= lastTree[f]) { // product of gammas of the children = gam/ord
                    int m = t == lastTree[f] ? mult[f]+1 : 1; nd.push_back({f, t}); ord.push_back(o); gam.push_back(gam[f]/lo*gam[t]*o); sig.push_back(sig[f]*sig[t]*m); lastTree.push_back(t); mult.push_back(m); } } first[o+1] = nd.size(); } }
    // returns: e12 = max |gamma b.Phi - 1| through order q-1; C = 2-norm over trees of order q of (b.Phi-1/gamma)/sigma ; Cinf = max of it ; D = same norm for order q of b.Phi/sigma
    template<class T> void eval(const Method<T> &M, int q, double &e, double &C, double *Cinf = nullptr) const { static thread_local std::vector<std::array<T, 19>> w, Aw; int n = first[q+1], n1 = first[q]; w.resize(n1); Aw.resize(n1); e = 0; double s = 0, ci = 0;
        for (int i = 0; i < n; i++) { std::array<T, 19> v; if (i == 0) for (T &x : v) x = 1; else { const T *p = w[nd[i].l].data(), *r = Aw[nd[i].r].data(); for (int k = 0; k < 19; k++) v[k] = p[k]*r[k]; }
            T d = 0; for (int k = 0; k < 19; k++) d += M.b[k]*v[k]; double g = gam[i]; if (ord[i] < q) { e = std::max(e, (double)ab(T(d*g-1))); w[i] = v; if (ord[i] < q) { auto &u = Aw[i]; u[0] = 0; for (int k = 1; k < 19; k++) { T z = 0; for (int j = 0; j < k; j++) z += M.A[k][j]*v[j]; u[k] = z; } } }
            else { double x = (double)(d-T(1)/T(g))/sig[i]; s += x*x; ci = std::max(ci, std::fabs(x)); } } C = std::sqrt(s); if (Cinf) *Cinf = ci; } };
