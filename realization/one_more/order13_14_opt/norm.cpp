// Order conditions and principal error norm for any number of stages (<= 40), long double.   g++ -O3 -march=native -shared -fPIC -o libnorm.so norm.cpp
// int norm(s, q, A (s*s, row by row), b, out): out[0] = max |gamma b.Phi - 1| for orders < q, out[1] = C_q = 2-norm over the trees of order q of (b.Phi - 1/gamma)/sigma, out[2] = largest entry, returns the number of trees of order q
#include <vector>
#include <cmath>
#include <algorithm>
#include <map>
typedef long double T;
struct Trees { std::vector<int> l, r, ord, last, mult; std::vector<double> gam, sig; int first[18];
  Trees(int q) { auto add = [&](int a, int b, int o, double g, double s, int la, int m) { l.push_back(a); r.push_back(b); ord.push_back(o); gam.push_back(g); sig.push_back(s); last.push_back(la); mult.push_back(m); };
    add(-1, -1, 1, 1, 1, -1, 0); first[1] = 0; first[2] = 1;       // index i: forest, and the tree obtained by joining it to a root
    for (int o = 2; o <= q; o++) { for (int a = 1; a < o; a++) for (int f = first[a]; f < first[a+1]; f++) for (int t = first[o-a]; t < first[o-a+1]; t++) if (t >= last[f]) { int m = t == last[f] ? mult[f]+1 : 1; add(f, t, o, gam[f]/a*gam[t]*o, sig[f]*sig[t]*m, t, m); } first[o+1] = l.size(); } } };
extern "C" int norm(int s, int q, const T *A, const T *b, double *out) { static std::map<int, Trees*> M; if (!M.count(q)) M[q] = new Trees(q); const Trees &t = *M[q]; int n = t.first[q+1], n1 = t.first[q]; static std::vector<T> w, u; w.resize((size_t)n1*s); u.resize((size_t)n1*s); double e = 0, S = 0, ci = 0; T v[40];
  for (int i = 0; i < n; i++) { if (i == 0) for (int k = 0; k < s; k++) v[k] = 1; else { const T *p = &w[(size_t)t.l[i]*s], *r = &u[(size_t)t.r[i]*s]; for (int k = 0; k < s; k++) v[k] = p[k]*r[k]; }
    T d = 0; for (int k = 0; k < s; k++) d += b[k]*v[k]; T g = t.gam[i];
    if (i < n1) { e = std::max(e, (double)std::fabs(d*g-1)); T *x = &w[(size_t)i*s], *y = &u[(size_t)i*s]; for (int k = 0; k < s; k++) { x[k] = v[k]; T z = 0; const T *a = A+k*s; for (int j = 0; j < k; j++) z += a[j]*v[j]; y[k] = z; } }
    else { double x = (double)(d-1/g)/t.sig[i]; S += x*x; ci = std::max(ci, std::fabs(x)); } } out[0] = e; out[1] = std::sqrt(S); out[2] = ci; return n-n1; }
