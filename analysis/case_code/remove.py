"""Stage-removal continuation on the spine-tree (linear-order) system.
usage: python remove.py p s source j_list   source = path to .npy (x = lower A, b) or 'khashin'
"""
import sys, itertools, math
import numpy as np
import jax, jax.numpy as jnp
from scipy.optimize import least_squares
jax.config.update("jax_enable_x64", True)
p, s = int(sys.argv[1]), int(sys.argv[2]); src = sys.argv[3]
js = [int(t) for t in sys.argv[4].split(",")]
words = []
for m in range(2, p + 1):
    for w in itertools.product("AC", repeat=m - 2):
        z = 1
        for k, ch in enumerate(w):
            if ch == "C": z *= (k + 2)
        words.append((w, z / math.factorial(m)))
def make(s):
    il = np.tril_indices(s, -1); M = len(il[0])
    def res(x):
        A = jnp.zeros((s, s)).at[il].set(x[:M]); b = x[M:]; c = A.sum(1)
        cache = {(): c}; out = [b.sum() - 1.0]
        for w, rhs in words:
            v = cache.get(w)
            if v is None:
                v = cache[w[:-1]]; v = A @ v if w[-1] == "A" else c * v; cache[w] = v
            out.append(b @ v / rhs - 1.0)
        return jnp.stack(out)
    return il, M, jax.jit(res), jax.jit(jax.jacfwd(res))
il, M, f, J = make(s)
if src == "khashin":
    A = np.zeros((s, s)); b = np.zeros(s)
    for line in open("/Users/user/Research/Projects/2026_high_order_exact_RK/data/khashin13_order9_refined_S1.txt"):
        t = line.split()
        if not t or t[0] == "#": continue
        if t[0] == "a": A[int(t[1]) - 1, int(t[2]) - 1] = float(t[3][:30])
        if t[0] == "b": b[int(t[1]) - 1] = float(t[2][:30])
    x0 = np.concatenate([A[il], b])
else:
    x0 = np.load(src)
print(f"p={p} s={s} start maxres={np.abs(np.asarray(f(x0))).max():.1e}", flush=True)
il2, M2, f2, J2 = make(s - 1)
for j in js:  # 0-based stage index to remove
    mask = np.zeros(M + s, bool)
    for k, (r_, c_) in enumerate(zip(*il)):
        if c_ == j: mask[k] = True
    mask[M + j] = True
    x = x0.copy()
    for w in np.logspace(-3, 4, 15):
        fun = lambda x: np.concatenate([np.asarray(f(x)), w * x[mask]])
        jac = lambda x: np.vstack([np.asarray(J(x)), w * np.eye(M + s)[mask]])
        x = least_squares(fun, x, jac=jac, method="lm", max_nfev=1500, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
    # delete stage j
    A = np.zeros((s, s)); A[il] = x[:M]; b = x[M:]
    keep = [i for i in range(s) if i != j]
    A2 = A[np.ix_(keep, keep)]; b2 = b[keep]
    y0 = np.concatenate([A2[il2], b2])
    r = least_squares(lambda y: np.asarray(f2(y)), y0, jac=lambda y: np.asarray(J2(y)), method="lm", max_nfev=8000, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    print(f"remove stage {j+1}: penalized stage max={np.abs(x[mask]).max():.1e}, final {s-1}-stage maxres={np.abs(r.fun).max():.1e} maxcoef={np.abs(r.x).max():.1e}", flush=True)
    if np.abs(r.fun).max() < 1e-12:
        np.save(f"rm_p{p}_s{s-1}_from{s}_j{j+1}.npy", r.x)
