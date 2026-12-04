"""Rank-truncated Gauss-Newton (pseudo-inverse of J^T J, rank cut at the largest eigenvalue gap) in mpmath,
from a high-precision point. Usage: python -u mp_gn11c.py FILE dps steps"""
import sys, time, numpy as np, mpmath as mp
sys.path.insert(0, '/home/user/rk_cs/search')
from rkfast import Evaluator
f = sys.argv[1]; mp.mp.dps = int(sys.argv[2]); steps = int(sys.argv[3])
x = np.array([mp.mpf(l.strip()) for l in open(f) if l.strip() and not l.startswith("#")], dtype=object); x0 = x.copy()
s = int(round((-1 + (1 + 8 * len(x)) ** 0.5) / 2))
E = Evaluator(s, 11, dtype=object, one=mp.mpf(1))
for it in range(steps + 1):
    t0 = time.time(); r, J = E.residual_jacobian(x); rn = max(abs(v) for v in r)
    print(f"step {it}: max|res| {mp.nstr(rn, 3)} dist {mp.nstr(max(abs(x[j]-x0[j]) for j in range(len(x))), 3)} ({time.time()-t0:.0f} s)", flush=True)
    if it == steps or rn < mp.mpf(10) ** (-(mp.mp.dps - 8)): break
    H = mp.matrix((J.T @ J).tolist()); g = mp.matrix(list(J.T @ r))
    ev, Q = mp.eigsy(H)
    order = sorted(range(len(ev)), key=lambda i: -abs(ev[i])); e = [abs(ev[i]) for i in order]
    gaps = [e[i] / e[i + 1] if e[i + 1] > 0 else mp.inf for i in range(len(e) - 1)]
    k = sum(1 for v in e if v > e[0] * mp.mpf(10) ** (-int(sys.argv[4])))
    print(f"   rank {k}: eigenvalues of J^T J around the cut {mp.nstr(e[k-2],3)} {mp.nstr(e[k-1],3)} | {mp.nstr(e[k],3) if k < len(e) else '-'} {mp.nstr(e[k+1],3) if k+1 < len(e) else ''} (threshold 1e-{sys.argv[4]})", flush=True)
    dx = [mp.mpf(0)] * len(x)
    for i in order[:k]:
        coef = sum(Q[j, i] * g[j] for j in range(len(x))) / ev[i]
        for j in range(len(x)): dx[j] += coef * Q[j, i]
    x = np.array([x[j] - dx[j] for j in range(len(x))], dtype=object)
with open(f.replace('_mp50.txt', '_mp%d.txt' % mp.mp.dps), 'w') as out:
    out.write(f"# refined at {mp.mp.dps} digits (rank-truncated Gauss-Newton), max|res| {mp.nstr(rn, 3)}; rkjit layout\n")
    for v in x: out.write(mp.nstr(v, mp.mp.dps - 5) + "\n")
