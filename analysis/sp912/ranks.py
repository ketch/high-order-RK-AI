"""Rank profiles of right vectors {1, v_w : |w| <= L} (stages 1..s-1) and left vectors
{b, b^T u : |u| <= L} (stages 2..s) at spine solutions.  Numerical rank by the largest gap in the
singular values (gap ratio printed)."""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from spinejit import Spine, words

def nrank(M):
    sv = np.linalg.svd(M, compute_uv=False); sv = sv[sv > 0]
    if len(sv) < 2: return len(sv), np.inf
    g = sv[:-1] / sv[1:]; i = np.argmax(g)
    return (i + 1, g[i]) if g[i] > 1e6 else (len(sv), g[i])

def profile(x, s, p):
    sp = Spine(s, p); A, b, c = sp.to_full(x); C = np.diag(c)
    R, L = [], []
    par, op, Ln, _ = words(p)
    V = [c]; U = [b]
    for w in range(1, len(par)):
        V.append((A if op[w] == 0 else C) @ V[par[w]])
        U.append(U[par[w]] @ (A if op[w] == 0 else C))
    V = np.array(V); U = np.array(U)
    for l in range(0, p - 1):
        sel = Ln <= l
        R.append(nrank(np.vstack([np.ones(s), V[sel]])[:, :s - 1])[0])
        L.append(nrank(U[sel][:, 1:])[0])
    return R, L

if __name__ == "__main__":
    for f in sys.argv[1:]:
        x = np.load(f); nx = len(x); s = [k for k in range(3, 20) if (k - 1) * (k + 2) // 2 == nx][0]
        p = int(f.split("_p")[1].split("_")[0]) if "_p" in f else 9
        R, L = profile(x, s, p)
        print(os.path.basename(f)[:34], f"s={s} p={p}", "right ranks", R, "left ranks", L)
