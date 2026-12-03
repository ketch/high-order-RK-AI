"""Stage removal on the spine system: from an s-stage solution of Sp(p,s), drive stage j to be unused
(b_j = 0 and a_ij = 0 for i > j) while keeping the spine residual small, then delete stage j and
polish on Sp(p, s-1).

mode=tau (default): continuation in tau = |m_j(x)| (m_j = stage-j entries b_j, a_ij (i>j)): solve
[r(x); |m_j(x)|/tau - 1] = 0 by LM for decreasing tau, adaptive ratio; a step is accepted only if
max|r| < 1e-10 and max coefficient < 1e5.  It stops when tau < 1e-9 or after 8 failed reductions.
mode=pen: penalty continuation, LM on [r(x); w * m_j(x)] for w = 10^(-2), ..., 10^6 (warm start).
Then delete stage j and run LM (plain, then Tikhonov-continuation from lam=1e-8 if that fails).
Reduced coordinates as in spinejit.py; j is 1-based, 2 <= j <= s.

usage: python remove_sp.py p s source j_list [pfinal=p] [tag=..] [outdir=.]
   source: .npy with reduced x for (p_source=p, s), or 'known:<name>' (known13.py, s = 13),
           or 'pert:<name>:<seed>:<eps>' (known method + random perturbation, re-solved first)
   pfinal: order of the target system after deletion (e.g. p-1 for a control (9,13)->(8,12))
Output line per j: tag j phi_end maxres_pen maxcoef_pen | final maxres maxcoef c2 cs
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for d in ("../../search", "search"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
import numpy as np
from spinejit import Spine
from lm import lm

p, s = int(sys.argv[1]), int(sys.argv[2]); src = sys.argv[3]
js = [int(t) for t in sys.argv[4].split(",")]
opt = dict(a.split("=") for a in sys.argv[5:])
pf = int(opt.get("pfinal", p)); outdir = opt.get("outdir", "."); tag = opt.get("tag", src.replace("/", "_"))
sp = Spine(s, p)

def safe_lm(f, J, x, it):
    try:
        return lm(f, J, x, "chol", it)[0]
    except np.linalg.LinAlgError:
        return x

if src.startswith("known:") or src.startswith("pert:"):
    from known13 import known13
    parts = src.split(":")
    A, b = known13()[parts[1]]
    x0 = sp.from_full(A, b)
    if src.startswith("pert:"):
        rng = np.random.default_rng(int(parts[2])); eps = float(parts[3])
        x0 = x0 + eps * rng.standard_normal(len(x0)) * np.maximum(np.abs(x0), 0.1)
        x0 = safe_lm(sp.res, lambda x: sp(x)[1].copy(), x0, 3000)
else:
    x0 = np.load(src)
print(f"# source {src}: Sp({p},{s}) maxres {np.abs(sp.res(x0)).max():.2e}", flush=True)

def stage_mask(s, j):
    """indices of b_j and a_ij (i>j) in the reduced layout (1-based j >= 2)."""
    nc = s - 1; idx = []
    for i in range(j + 1, s + 1):
        idx.append(nc + (i - 2) * (i - 3) // 2 + (j - 2))
    idx.append(nc + (s - 1) * (s - 2) // 2 + (j - 2))
    return np.array(idx)

def delete(x, s, j):
    Af, bf, cf = Spine(s, 2).to_full(x)
    keep = [i for i in range(s) if i != j - 1]
    A2 = Af[np.ix_(keep, keep)]; b2 = bf[keep]
    return Spine(s - 1, 2).from_full(A2, b2)

sp2 = Spine(s - 1, pf)
def penalty_path(x, mk):
    for w in 10.0 ** np.arange(-2, 6.01, 0.5):
        f = lambda x: np.concatenate([sp.res(x), w * x[mk]])
        def J(x):
            Jm = np.zeros((len(mk), len(x))); Jm[np.arange(len(mk)), mk] = w
            return np.vstack([sp(x)[1], Jm])
        x = safe_lm(f, J, x, 1000)
    return x

def tau_path(x, mk, verbose):
    """Continuation in tau: solve r(x) = 0 and |m_j(x)| = tau for decreasing tau (adaptive ratio)."""
    tau = np.linalg.norm(x[mk]); q = 0.7; fails = 0; hist = []
    nsteps = 0
    while tau > 1e-9 and fails < 8 and nsteps < int(opt.get('maxsteps', 200)):
        nsteps += 1
        t1 = tau * q
        f = lambda z: np.concatenate([sp.res(z), [np.linalg.norm(z[mk]) / t1 - 1.0]])
        def J(z):
            g = np.zeros(len(z)); nm = np.linalg.norm(z[mk]); g[mk] = z[mk] / (nm * t1 + 1e-300)
            return np.vstack([sp(z)[1], g])
        z = safe_lm(f, J, x, 400)
        rz = f(z); A_, b_, _ = sp.to_full(z); mc = max(np.abs(A_).max(), np.abs(b_).max())
        if np.all(np.isfinite(rz)) and np.abs(rz[:-1]).max() < 1e-10 and abs(rz[-1]) < 1e-3 and mc < float(opt.get('maxcoef', 1e4)):
            x = z; tau = np.linalg.norm(z[mk]); q = max(q * q, 0.1) if q < 0.95 else 0.7; fails = 0
            hist.append((tau, mc))
            if verbose: print(f"#   tau={tau:.2e} maxcoef={mc:.2e}", flush=True)
        else:
            q = np.sqrt(q); fails += 1
    return x, hist

mode = opt.get("mode", "tau")
for j in js:
    mk = stage_mask(s, j); x = x0.copy()
    if mode == "pen":
        x = penalty_path(x, mk); hist = []
    else:
        x, hist = tau_path(x, mk, int(opt.get("verbose", 0)))
    phi = np.abs(x[mk]).max(); mrp = np.abs(sp.res(x)).max()
    A_, b_, _ = sp.to_full(x); mcp = max(np.abs(A_).max(), np.abs(b_).max())
    y = delete(x, s, j)
    f2 = sp2.res; J2 = lambda y: sp2(y)[1].copy()
    y1 = safe_lm(f2, J2, y, 6000)
    if np.abs(f2(y1)).max() > 1e-11:  # Tikhonov continuation from the deleted point
        yt = y.copy(); lam = 1e-8
        while lam >= 1e-15:
            sl = np.sqrt(lam)
            yt = safe_lm(lambda z: np.concatenate([f2(z), sl * z]),
                         lambda z: np.vstack([J2(z), sl * np.eye(len(z))]), yt, 600)
            lam /= 10
        yt = safe_lm(f2, J2, yt, 6000)
        if np.abs(f2(yt)).max() < np.abs(f2(y1)).max():
            y1 = yt
    r = f2(y1); A2, b2, c2 = sp2.to_full(y1)
    mr = np.abs(r).max(); mc = max(np.abs(A2).max(), np.abs(b2).max())
    hs = " path(tau,maxcoef): " + " ".join(f"{a:.1e}/{b:.0f}" for a, b in hist[::max(1, len(hist)//6)] + hist[-1:]) if hist else ""
    print(f"{tag} j={j} phi={phi:.1e} pen_maxres={mrp:.1e} pen_maxcoef={mcp:.1e} | Sp({pf},{s-1}) maxres={mr:.2e} maxcoef={mc:.2e} c2={c2[1]:.3e} cs={c2[-1]:.6f}" + hs, flush=True)
    if mr < 1e-11:
        np.save(os.path.join(outdir, f"rm_{tag}_p{pf}_s{s-1}_j{j}.npy"), y1)
