"""Linear seeds with prescribed nodes of the zero-weight stages, by continuation from a given tableau.
move(v, s, Q, targets): v = strictly lower part of A row by row, then b; targets = {stage (1-based): node}. Least-norm Newton steps."""
import sys; sys.dont_write_bytecode = True
import numpy as np
from seedlin import jac, words_res, unpack
CUT = 1e-8                    # relative cutoff of singular values (order 12: 1e-12)
def flat(A, b): return np.array([float(x) for i, r in enumerate(A) for x in r[:i]] + [float(x) for x in b])
def correct(v, s, Q, nodes, it=12):
    for k in range(it):
        r = words_res(v, s, Q, nodes); m = abs(r).max()
        if m < 1e-13: return v, m
        D = jac(v, s, Q, nodes); w = 1/np.maximum(np.linalg.norm(D, axis=1), 1e-30); U, S, V = np.linalg.svd(D*w[:, None], full_matrices=False); k = S > CUT*S[0]; v = v - V[k].T @ ((U[:, k].T @ (r*w))/S[k])
    return v, abs(words_res(v, s, Q, nodes)).max()
def move(v, s, Q, targets, h=.1, verbose=False, hmin=1e-3):
    c0 = unpack(v, s)[0].sum(1); t = 0.0; T = sorted(targets.items())
    while t < 1:
        u = min(1.0, t+h); n = [(i, c0[i-1]*(1-u)+x*u) for i, x in T]; w, m = correct(v, s, Q, n)
        if m < 1e-11 and abs(w).max() < 1e5 and abs(w-v).max() < 3*max(1, abs(v).max()): v, t = w, u; h = min(.25, h*1.5)
        else: h /= 3
        if verbose: print("   t %.4f h %.4f residual %.1e size %.1f" % (t, h, m, abs(v).max()), flush=True)
        if h < hmin: return None
    return v
