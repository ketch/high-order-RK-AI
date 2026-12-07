"""Methods of order P for linear problems (all words) with s stages, lower triangular.
Unknowns: A (selected entries), b.  c = A1.  Optional prescribed or tied nodes (linear equations on row sums)."""
import numpy as np
from core import lm
class Seed:
    def __init__(self, s, P, zero_diag=(0,), zero_b=(), ties=(), fixed=None):
        """ties: pairs of stages with equal nodes; fixed: dict stage -> node"""
        self.s, self.P, self.ties, self.fixed = s, P, list(ties), dict(fixed or {})
        self.ent = [(i, j) for i in range(s) for j in range(i+1) if not (i == j and i in zero_diag)]
        self.I = np.array([e[0] for e in self.ent]); self.J = np.array([e[1] for e in self.ent])
        self.m = len(self.ent); self.bi = np.array([i for i in range(s) if i not in zero_b])
        self.N = self.m+len(self.bi)
    def unpack(self, x):
        A = np.zeros((self.s, self.s)); A[self.I, self.J] = x[:self.m]
        b = np.zeros(self.s); b[self.bi] = x[self.m:]; return A, b
    def resjac(self, x, jac=True):
        s, m = self.s, self.m; A, b = self.unpack(x); c = A.sum(1); ar = np.arange(m)
        dc = np.zeros((s, m)); dc[self.I, ar] = 1
        R, Js = [], []
        X = np.ones((1, s)); dX = np.zeros((1, s, m))
        for j in range(self.P):
            R.append((j+1)*(X@b)-1)
            if jac:
                G = np.zeros((len(X), self.N)); G[:, :m] = np.einsum('b,lbm->lm', b, dX); G[:, m:] = X[:, self.bi]
                Js.append((j+1)*G)
            if j < self.P-1:
                XA = (j+1)*X@A.T; XC = X*c
                if jac:
                    dA = np.einsum('ab,lbm->lam', A, dX, optimize=True); dA[:, self.I, ar] += X[:, self.J]; dA *= j+1
                    dC = dX*c[None, :, None]+X[:, :, None]*dc[None]
                    # words ending in A or C on 1 coincide: keep one of them at the first step
                    dX = dC if j == 0 else np.concatenate([dA, dC])
                X = XC if j == 0 else np.concatenate([XA, XC])
        for (i, j) in self.ties:
            R.append([c[i]-c[j]]); 
            if jac: G = np.zeros((1, self.N)); G[0, :m] = dc[i]-dc[j]; Js.append(G)
        for i, v in self.fixed.items():
            R.append([c[i]-v])
            if jac: G = np.zeros((1, self.N)); G[0, :m] = dc[i]; Js.append(G)
        R = np.concatenate(R)
        return (R, np.concatenate(Js)) if jac else R
    def analyze(self, x):
        """dimension of the kernel of the Jacobian, and of its projection to the nodes"""
        r, J = self.resjac(x); U, S, Vt = np.linalg.svd(J, full_matrices=True)
        S = np.concatenate([S, np.zeros(self.N-len(S))]) if len(S) < self.N else S
        rk = int((S > 1e-8*S[0]).sum()); K = Vt[rk:].T
        dc = np.zeros((self.s, self.N)); dc[self.I, np.arange(self.m)] = 1
        sv = np.linalg.svd(dc@K, compute_uv=False) if K.shape[1] else np.zeros(1)
        return self.N-rk, int((sv > 1e-6).sum()), S[max(rk-1, 0)], S[rk] if rk < len(S) else 0.
