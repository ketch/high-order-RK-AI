"""Spine-tree ("(1.3)-type", Butcher 1985 eq. (1.3)) subsystem feasibility test.
Conditions: b^T Z_{m-1}...Z_2 c = z_2...z_{m-1}/(n+m)!, Z_i in {A, C=diag(c)}, z_i = 1 (A) or i (C),
for 2 <= m <= p.  Unknowns: strictly lower A (c = A 1) and b.
Residual is scaled: r = (n+m)!/(prod z) * b^T(...)c - 1.
usage: python spine.py p s nstarts seed [n] [with_b1]
"""
import sys, itertools, math, time
import numpy as np
import jax, jax.numpy as jnp
from scipy.optimize import least_squares
jax.config.update("jax_enable_x64", True)

p, s, nst, seed = map(int, sys.argv[1:5])
n = int(sys.argv[5]) if len(sys.argv) > 5 else 0
withb1 = int(sys.argv[6]) if len(sys.argv) > 6 else 0
words = []
for m in range(2, p + 1):
    for w in itertools.product("AC", repeat=m - 2):  # w[0] = Z_2, ..., w[-1] = Z_{m-1}
        z = 1
        for k, ch in enumerate(w):
            if ch == "C": z *= (k + 2)
        words.append((w, z / math.factorial(n + m)))
il = np.tril_indices(s, -1); M = len(il[0])

def res(x):
    A = jnp.zeros((s, s)).at[il].set(x[:M]); b = x[M:]
    c = A.sum(1)
    out = []
    # build vectors by DFS over words sharing prefixes
    cache = {(): c}
    for w, rhs in words:
        v = cache.get(w)
        if v is None:
            v = cache[w[:-1]]
            v = A @ v if w[-1] == "A" else c * v
            cache[w] = v
        out.append(b @ v / rhs - 1.0)
    if withb1:
        out.append(b.sum() * math.factorial(n) - 1.0) if n == 0 else None
    return jnp.stack(out)

f = jax.jit(res); J = jax.jit(jax.jacfwd(res))
rng = np.random.default_rng(seed)
print(f"p={p} s={s} n={n} eqs={len(words)+withb1} unknowns={M+s}", flush=True)
best = []
for k in range(nst):
    cn = np.sort(rng.uniform(0, 1, s)); cn[0] = 0
    A = np.zeros((s, s))
    for i in range(1, s):
        w = rng.dirichlet(np.ones(i)); A[i, :i] = cn[i] * w
    b = rng.uniform(0, 1, s); b /= b.sum()
    x0 = np.concatenate([A[il], b])
    t0 = time.time()
    r = least_squares(lambda x: np.asarray(f(x)), x0, jac=lambda x: np.asarray(J(x)), method="lm", max_nfev=int(sys.argv[7]) if len(sys.argv)>7 else 3000, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    mr = np.abs(r.fun).max(); mx = np.abs(r.x).max()
    best.append((mr, mx, k))
    print(f"start {k}: maxres={mr:.2e} maxcoef={mx:.2e} nfev={r.nfev} t={time.time()-t0:.1f}s", flush=True)
    if mr < 1e-12:
        np.save(f"sol_p{p}_s{s}_n{n}_k{k}_seed{seed}.npy", r.x)
best.sort()
print("summary best:", best[:5])
print("successes (<1e-12):", sum(1 for b_ in best if b_[0] < 1e-12), "of", nst)
