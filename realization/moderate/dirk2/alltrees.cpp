// All order conditions (every rooted tree) through order p and the trees of order p+1 optionally, from a tableau file only.  Quadruple precision, or pairs of them (about 66 digits) with -DWIDE.
// Scaling: v_t = derivative vector of the tree t divided by its exact coefficient, so that the exact value at node c is c^(|t|-1); w_t = |t| A v_t (exact c^|t|);
// the condition is |t| b.v_t = 1.  Trees of order <= p-2 are stored; larger ones are streamed.  usage: alltrees FILE p
#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#ifdef WIDE
typedef __float128 R;
struct Q { R h, l; Q(R a = 0, R b = 0) : h(a), l(b) {} Q(int a) : h(a), l(0) {} explicit operator double() const { return (double)h; } };
static inline Q two(R a, R b) { R s = a+b, t = s-a; return Q(s, (a-(s-t))+(b-t)); }
static inline Q quick(R a, R b) { R s = a+b; return Q(s, b-(s-a)); }
static inline Q prod(R a, R b) { const R c = (R)(1LL << 57)+1; R p = a*b, t = c*a, x = t-(t-a), y = a-x; t = c*b; R u = t-(t-b), v = b-u; return Q(p, ((x*u-p)+x*v+y*u)+y*v); }
static inline Q operator+(const Q& a, const Q& b) { Q s = two(a.h, b.h), t = two(a.l, b.l); s = quick(s.h, s.l+t.h); return quick(s.h, s.l+t.l); }
static inline Q operator-(const Q& a) { return Q(-a.h, -a.l); }
static inline Q operator-(const Q& a, const Q& b) { return a+(-b); }
static inline Q operator*(const Q& a, const Q& b) { Q p = prod(a.h, b.h); return quick(p.h, p.l+(a.h*b.l+a.l*b.h)); }
static inline Q& operator+=(Q& a, const Q& b) { a = a+b; return a; }
static inline bool operator>(const Q& a, const Q& b) { return a.h > b.h || (a.h == b.h && a.l > b.l); }
static Q fabsq(const Q& x) { return x.h < 0 ? -x : x; }
static Q inv(const Q& b) { Q x(1/b.h); for (int i = 0; i < 2; i++) x = x+x*(Q(1)-b*x); return x; }
static Q rd(const char* c) {                                              // decimal string, exact digit accumulation
  bool neg = false; Q v(0); int e = 0; bool dot = false; if (*c == '-') { neg = true; c++; } for (; *c && *c != 'e'; c++) { if (*c == '.') dot = true; else { if (*c < '0' || *c > '9') { puts("bad number"); exit(1); } v = v*Q(10)+Q(*c-'0'); if (dot) e--; } }
  if (*c == 'e') e += atoi(c+1); Q t(1); for (int i = 0; i < abs(e); i++) t = t*Q(10); v = e < 0 ? v*inv(t) : v*t; return neg ? -v : v; }
#else
typedef __float128 Q;
static Q rd(const char* c) { return strtoflt128(c, 0); }
#endif
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
using namespace std;
int s, p; vector<Q> A, b, bA; vector<vector<Q>> W; vector<long> cnt; vector<Q> worst; vector<Q> buf; vector<Q> newW;
static void leaf(int n, const Q* v){
  Q d = 0; for (int i = 0; i < s; i++) d += b[i]*v[i]; d = fabsq(Q(n)*d-Q(1)); if (d > worst[n]) worst[n] = d; cnt[n]++;
  if (n == p-1) { Q e = 0; for (int i = 0; i < s; i++) e += bA[i]*v[i]; e = fabsq(Q(p)*Q(n)*e-Q(1)); if (e > worst[p]) worst[p] = e; cnt[p]++; }   // the tree [t] of order p
  if (n <= p-2) for (int i = 0; i < s; i++) { Q x = 0; for (int j = 0; j <= i; j++) x += A[i*s+j]*v[j]; newW.push_back(Q(n)*x); }
}
// children in nonincreasing (size, index)
static void rec(int n, int rem, int msize, long mindex, int depth){
  const Q* v = &buf[depth*s]; if (!rem) { leaf(n, v); return; }
  for (int k = min(rem, msize); k >= 1; k--) {
    long N = (long)(W[k].size()/s); long top = (k == msize) ? min(mindex, N-1) : N-1;
    for (long q = top; q >= 0; q--) { const Q* w = &W[k][q*s]; Q* u = &buf[(depth+1)*s]; for (int i = 0; i < s; i++) u[i] = v[i]*w[i]; rec(n, rem-k, k, q, depth+1); }
  }
}
int main(int argc, char** argv){
  p = atoi(argv[2]); ifstream f(argv[1]); string l; struct E { char c; int i, j; Q v; }; vector<E> es; s = 0;
  while (getline(f, l)) { if (l.empty() || l[0] == '#') continue; istringstream is(l); string t, x; int i, j = 0; is >> t >> i; if (t == "a") is >> j; is >> x; es.push_back({t[0], i, j, rd(x.c_str())}); s = max(s, i); }
  A.assign(s*s, 0); b.assign(s, 0); for (auto& e : es) if (e.c == 'a') { if (e.j > e.i) { puts("not lower triangular"); return 1; } A[(e.i-1)*s+e.j-1] = e.v; } else b[e.i-1] = e.v;
  bA.assign(s, 0); for (int i = 0; i < s; i++) for (int j = 0; j <= i; j++) bA[j] += b[i]*A[i*s+j];
  W.resize(p+1); cnt.assign(p+1, 0); worst.assign(p+1, 0); buf.assign((p+2)*s, 0); for (int i = 0; i < s; i++) buf[i] = 1;
  printf("stages %d\n", s);
  for (int n = 1; n <= p; n++) { newW.clear(); rec(n, n-1, min(n-1, p-2), 1L << 60, 0); W[n] = newW; if (n != p-1) printf("order %d: %ld trees, largest |gamma b Phi - 1| = %.2e\n", n, cnt[n], (double)worst[n]); else printf("order %d: %ld trees, %.2e\n", n, cnt[n], (double)worst[n]); fflush(stdout); }
}
