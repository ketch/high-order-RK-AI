"""Order test by power series in h (exact nonlinear test, one random combination of all trees of each order).
y' = f(y), y in R^2, f_i = quadratic polynomials + 1/(1+l(y)) + 1/((1+l1(y))(1+l2(y))): vertices with any number of children occur.
Multiple precision; returns |y1 - y(1)| coefficients of h^1..h^N divided by those of the exact solution scale."""
import numpy as np, mpmath as mp
M = mp.mpf
def test(A, b, N, seed=1):
    rng = np.random.default_rng(seed); s = len(b); R = lambda *k: np.array([M(int(v))/16 for v in rng.integers(-16, 17, k).ravel()], dtype=object).reshape(k)
    co, li = R(2, 6), R(3, 2); wt = R(2, 2)
    # truncated series arithmetic, coefficient arrays [order, stage]
    Z = lambda n: np.array([[M(0)]*n for _ in range(N+1)], dtype=object)
    def stepper(n):
        """incremental evaluation of f for n parallel series: call with coefficient m of y to get coefficient m of f"""
        Y = [Z(n), Z(n)]; L = [Z(n) for _ in range(3)]; V = [Z(n) for _ in range(3)]
        mul = lambda a, b, m: sum((a[i]*b[m-i] for i in range(m+1)), a[0]*0)
        def f(m, y):
            Y[0][m], Y[1][m] = y
            for q in range(3):
                L[q][m] = li[q, 0]*y[0]+li[q, 1]*y[1]+(1 if m == 0 else 0)
                if m == 0: assert all(v != 0 for v in L[q][0]); V[q][0] = 1/L[q][0]
                else: V[q][m] = -sum((L[q][i]*V[q][m-i] for i in range(1, m+1)), L[q][0]*0)*V[q][0]
            p = [mul(Y[0], Y[0], m), mul(Y[0], Y[1], m), mul(Y[1], Y[1], m), mul(V[1], V[2], m)]
            one = Y[0][0]*0+(1 if m == 0 else 0)
            return [co[i, 0]*one+co[i, 1]*y[0]+co[i, 2]*y[1]+co[i, 3]*p[0]+co[i, 4]*p[1]+co[i, 5]*p[2]+wt[i, 0]*V[0][m]+wt[i, 1]*p[3] for i in range(2)]
        return f
    y0 = [M(0), M(0)]; f = stepper(1); ex = [[M(0)], [M(0)]]; cur = [np.array([M(0)], dtype=object)]*2; exact = []
    for m in range(N+1):
        k = f(m, cur); cur = [k[i]/(m+1) for i in range(2)]; exact.append([cur[0][0], cur[1][0]])     # coefficient m+1
    g = stepper(s); cur = [np.array([M(0)]*s, dtype=object)]*2; out = []
    for m in range(N):
        k = g(m, cur); y1 = [b@k[i] for i in range(2)]; out.append(float(max(abs(y1[i]-exact[m][i])/max(abs(exact[m][i]), M(10)**-30) for i in range(2)))); cur = [A@k[i] for i in range(2)]
    return out
