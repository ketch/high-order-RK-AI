"""Section 3. Functional model for y'=M(t)y, M=sum M_k t^k: stage i applies an ARBITRARY functional sum_k lam[i,k] M_k
(an RK stage has lam[i,k]=c_i^k).  Order p = 2^p-1 conditions on words in M_0,M_1,...
 python3 functional_model.py dc          exact check of the divide-and-conquer stage count S(p+1)
 python3 functional_model.py num p s n [rk] [seed]   n random starts of scipy least squares; 'rk' forces lam=c^k (c free)"""
import sys, time
from fractions import Fraction as Q
import numpy as np
def words(p):
    out = [[(g,)] for g in range(1, p+1)]
    def rec(t):
        if t == 0: yield (); return
        for g in range(1, t+1):
            for r in rec(t-g): yield (g,)+r
    return [w for n in range(1, p+1) for w in rec(n)]
def target(w):
    v = Q(1); t = 0
    for g in reversed(w): t += g; v /= t
    return v
# ---------- divide and conquer -------------
def dc(P):
    """noncommutative polynomials as dict word->coef; every product functional(M)*vector is one stage"""
    cnt = [0]
    add = lambda a, b, s=Q(1): (lambda d: [d.__setitem__(k, d.get(k, Q(0))+s*v) for k, v in b.items()] and None or d)(dict(a))
    def stage(lam, v):
        cnt[0] += 1; o = {}
        for k, l in enumerate(lam):
            if l:
                for w, x in v.items(): o[(k+1,)+w] = o.get((k+1,)+w, Q(0)) + l*x
        return o
    y = [None]*(P+1); acc = [dict() for _ in range(P+1)]
    def solve(lo, hi):
        if hi - lo == 1:
            y[lo] = {(): Q(1)} if lo == 0 else {w: x/lo for w, x in acc[lo].items()}; return
        mid = (lo+hi)//2; solve(lo, mid)
        # outputs m in [mid,hi): sum_{n in [lo,mid)} M_{m-1-n} y_n ; k ranges over 0..hi-2-lo
        n1, n2 = mid-lo, hi-mid; N = n1+n2-1; kmin = mid-1-(mid-1)
        # transposed Toom: Toeplitz T[a][n]=M_{a+(n1-1-n)} (a=0..n2-1). With n'=n1-1-n it is Hankel M_{a+n'}.
        # Hankel h_{a+n'} = sum_i th_i^a th_i^n' mu_i(h), mu = Vandermonde^{-T}, i.e. h_j = sum_i th_i^j mu_i, j=0..N-1
        import sympy as sp
        th = [Q(i) for i in range(N)]
        W = sp.Matrix(N, N, lambda j, i: sp.Integer(i)**j if j else 1).inv()   # mu_i = sum_j W[i,j] h_j
        for i in range(N):
            lam = [Q(int(W[i, j].p), int(W[i, j].q)) for j in range(N)]
            v = {}
            for n in range(n1): v = add(v, y[lo+n], th[i]**(n1-1-n) if n1-1-n else Q(1))
            o = stage(lam, v)
            for a in range(n2): acc[mid+a] = add(acc[mid+a], o, th[i]**a if a else Q(1))
        solve(mid, hi)
    solve(0, P+1)
    for m in range(1, P+1):
        for w in words(P):
            assert y[m].get(w, Q(0)) == (target(w) if sum(w) == m else 0)
        assert all(sum(w) == m or x == 0 for w, x in y[m].items())
    return cnt[0]
S = {1: 0}
for n in range(2, 200): S[n] = S[n//2] + S[n-n//2] + n-1
# ---------- numerics -------------
def make(p, s, rk):
    W = words(p); idx = {w: i for i, w in enumerate(W)}; tg = np.array([float(target(w)) for w in W])
    L = np.tril_indices(s, -1); na = len(L[0]); nl = s if rk else s*p; n = na+s+nl
    # scale residuals by 1/target
    def f(x, jac=False):
        A = np.zeros((s, s)); A[L] = x[:na]; b = x[na:na+s]; z = x[na+s:]
        if rk: lam = z[:, None]**np.arange(p); 
        else: lam = z.reshape(s, p)
        one = np.ones(s); U = {(): (one, np.zeros((s, n)))}; r = np.empty(len(W)); J = np.empty((len(W), n)); AU = {(): U[()]}
        for w in W:       # suffix is shorter in weight, so already done
            v, dv = AU[w[1:]]; k = w[0]-1
            u = lam[:, k]*v; du = lam[:, k][:, None]*dv
            if rk:
                if k: du[np.arange(s), na+s+np.arange(s)] += k*z**(k-1)*v
            else: du[np.arange(s), na+s+np.arange(s)*p+k] += v
            i = idx[w]; r[i] = b@u/tg[i]-1; J[i] = b@du/tg[i]; J[i, na:na+s] += u/tg[i]
            Au = A@u; dAu = A@du; dAu[L[0], np.arange(na)] += u[L[1]]; AU[w] = (Au, dAu)
        return (r, J)
    return f, n
def num(p, s, N, rk, seed):
    from scipy.optimize import least_squares
    f, n = make(p, s, rk); rng = np.random.default_rng(seed)
    x = rng.normal(size=n); r, J = f(x); e = 1e-6; d = rng.normal(size=n)
    assert np.allclose((f(x+e*d)[0]-f(x-e*d)[0])/2/e, J@d, rtol=1e-5, atol=1e-4)
    best = []; t = time.time()
    for k in range(N):
        x0 = rng.normal(size=n)*0.6
        if rk: x0[-s:] = rng.uniform(0, 1, s)
        q = least_squares(lambda x: f(x)[0], x0, jac=lambda x: f(x)[1], method='trf', max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        best.append((np.abs(q.fun).max(), np.abs(q.x).max()))
        if time.time()-t > 50: break
    best.sort(); ok = sum(b[0] < 1e-11 for b in best)
    print(f"{'RK nodes' if rk else 'free functionals'} p={p} s={s}: unknowns {n}, conditions {2**p-1}, starts {len(best)}, solved {ok}; best (max rel. residual, max |x|):", ['%.1e, %.1e' % b for b in best[:3]], flush=True)
if __name__ == '__main__':
    if sys.argv[1] == 'dc':
        for P in range(1, 9): c = dc(P); assert c == S[P+1]; print('p=%d: all Taylor coefficients y_1..y_p exact with %d stages' % (P, c))
        print('S(p+1) vs (p^2-2p+8)/4:', [(p, S[p+1], (p*p-2*p+8)//4) for p in (10, 14, 16, 20, 24, 32, 64, 128)])
    else:
        p, s, N = map(int, sys.argv[2:5]); num(p, s, N, 'rk' in sys.argv, int(sys.argv[-1]) if sys.argv[-1].isdigit() and len(sys.argv) > 5 else 0)
