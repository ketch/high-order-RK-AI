"""Variable-projection version of spine.py: b eliminated by least squares (QR); unknowns = strictly lower A.
usage: python spine_vp.py p s nstarts seed maxnfev [family]
family: spine (default) | all  (all rooted trees up to order p, for comparison)
"""
import sys, itertools, math, time
import numpy as np
import jax, jax.numpy as jnp
from scipy.optimize import least_squares
jax.config.update("jax_enable_x64", True)
p, s, nst, seed, maxnfev = map(int, sys.argv[1:6])
family = sys.argv[6] if len(sys.argv) > 6 else "spine"
words = []
for m in range(2, p + 1):
    for w in itertools.product("AC", repeat=m - 2):
        z = 1
        for k, ch in enumerate(w):
            if ch == "C": z *= (k + 2)
        words.append((w, z / math.factorial(m)))
words.append(("ONE", 1.0))  # b^T 1 = 1
il = np.tril_indices(s, -1); M = len(il[0])
def rows(x):
    A = jnp.zeros((s, s)).at[il].set(x); c = A.sum(1)
    cache = {(): c}; R = []
    for w, rhs in words:
        if w == "ONE": R.append(jnp.ones(s)); continue
        v = cache.get(w)
        if v is None:
            v = cache[w[:-1]]; v = A @ v if w[-1] == "A" else c * v; cache[w] = v
        R.append(v / rhs)
    return jnp.stack(R), A
def res(x):
    Mat, _ = rows(x)
    Q, _ = jnp.linalg.qr(Mat)
    one = jnp.ones(Mat.shape[0])
    return one - Q @ (Q.T @ one)
f = jax.jit(res); J = jax.jit(jax.jacfwd(res))
def getb(x):
    Mat, _ = rows(x); return np.linalg.lstsq(np.asarray(Mat), np.ones(Mat.shape[0]), rcond=None)[0]
rng = np.random.default_rng(seed)
print(f"p={p} s={s} eqs={len(words)} unknowns(A)={M}", flush=True)
best = []
for k in range(nst):
    cn = np.sort(rng.uniform(0, 1, s)); cn[0] = 0
    A = np.zeros((s, s))
    for i in range(1, s):
        A[i, :i] = cn[i] * rng.dirichlet(np.ones(i))
    t0 = time.time()
    r = least_squares(lambda x: np.asarray(f(x)), A[il], jac=lambda x: np.asarray(J(x)), method="lm", max_nfev=maxnfev, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    b = getb(r.x); mr = np.abs(r.fun).max(); mx = max(np.abs(r.x).max(), np.abs(b).max())
    best.append((mr, mx, k))
    print(f"start {k}: maxres={mr:.2e} maxcoef={mx:.2e} nfev={r.nfev} t={time.time()-t0:.1f}s", flush=True)
    if mr < 1e-11:
        np.save(f"vp_sol_p{p}_s{s}_k{k}_seed{seed}.npy", np.concatenate([r.x, b]))
best.sort(); print("best:", [(f"{a:.1e}", f"{b_:.1e}", k) for a, b_, k in best[:6]])
print("successes (<1e-11):", sum(1 for b_ in best if b_[0] < 1e-11), "of", nst)
