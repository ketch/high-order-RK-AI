r"""numsearch2.py: numerical search (over C) for a T1(3) configuration, x' in {1, 2}, degree d.
Holomorphic formulation (fixed random charts, no SVD inside the residual).
Unknowns: U (x' polynomials in t^2..t^d, chart), for x' = 2 two null vectors of (U, JU, tU) (gap 2),
w5, w6 (chart of P_d), v (chart of the quotient P_(d+1)/Q), lam, xi_1..xi_nd.
W = U + DU + EU + <w5, w6>; Q = Q_1(U).  V = span(H0, v) in P_(d+1)/Q with H0 = image of W.
Residuals: gap of U; (d > minimal) J W and t W inside span(H0, v) (dim W1 = x + 3); A^2, AC - CA;
prod_k (C - xi_k) (nd = 3: blocks (2,2,1); nd = 2: (3,2); nd = 0: no diagonalizability = control).
usage: python3 -B numsearch2.py d xp nd nstarts seed"""
import sys, json
import numpy as np
from scipy.optimize import least_squares

def ops(D):
    J = np.zeros((D, D)); T = np.zeros((D, D)); Dm = np.zeros((D, D))
    for j in range(D - 1): J[j + 1, j] = 1.0 / (j + 1); T[j + 1, j] = 1.0
    for j in range(1, D): Dm[j - 1, j] = j
    return J, T, Dm

class Prob:
    def __init__(self, d, xp, nd, rng):
        self.d, self.xp, self.nd = d, xp, nd
        D = self.D = d + 2
        self.J, self.T, self.Dm = ops(D)
        c = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
        self.EU = c(d - 1, d - 1); self.G = c(d, d); self.ea = c(6, 6)
        self.nq = xp + 2; self.qd = (d + 1) - self.nq          # quotient dimension
        self.RQ = c(3 * xp, self.nq); self.E = c(d + 1, self.qd)
        self.nws = 3 * xp + 2; self.R2 = c(self.nws, 4)
        self.L = c(5, self.qd); self.v0 = c(self.qd); self.Nv = c(self.qd, self.qd - 1)
        self.nWc = d - (xp + 2) - 2; self.nW = 2 * self.nWc; self.nv = self.qd - 1
        self.n = (d - 1 - xp) * xp + (8 if xp == 2 else 0) + self.nW + self.nv + 1 + nd
    def build(self, z):
        d, xp, D = self.d, self.xp, self.D; k = 0
        m = (d - 1 - xp) * xp; X = z[k:k + m].reshape(d - 1 - xp, xp); k += m
        U = np.zeros((D, xp), complex); U[2:d + 1] = self.EU[:, :xp] + self.EU[:, xp:] @ X
        Qs = np.hstack([U, self.J @ U, self.T @ U]); res = []
        if xp == 2:
            N = self.ea[:, :2] + self.ea[:, 2:] @ z[k:k + 8].reshape(4, 2); k += 8
            res.append((Qs @ N).ravel())
        a = z[k:k + self.nW].reshape(self.nWc, 2); k += self.nW
        Wx = np.zeros((D, 2), complex); Wx[1:d + 1] = self.G[:, :2] + self.G[:, 2:2 + self.nWc] @ a
        cv = z[k:k + self.nv]; k += self.nv
        lam = z[k]; k += 1; xis = z[k:k + self.nd]
        DU = self.Dm @ U
        Ws = np.hstack([U, DU, self.T @ DU, Wx])
        Qb = Qs @ self.RQ
        M = np.hstack([Qb[1:], self.E]); Mi = np.linalg.inv(M)
        pi = lambda Y: (Mi @ Y[1:])[self.nq:]
        H = pi(Ws) @ self.R2
        v = self.v0 + self.Nv @ cv
        B = np.hstack([H, v[:, None]])
        LBi = np.linalg.inv(self.L @ B)
        co = lambda Y: LBi @ (self.L @ Y)
        JW = pi(self.J @ Ws); TW = pi(self.T @ Ws)
        if self.qd > 5:
            res += [(JW - B @ co(JW)).ravel(), (TW - B @ co(TW)).ravel()]
        e5 = np.zeros((5, 1)); e5[4] = 1
        Kw = np.hstack([co(pi(Ws) @ self.R2), e5]); Kwi = np.linalg.inv(Kw)
        A = np.hstack([co(JW @ self.R2), np.zeros((5, 1))]) @ Kwi
        C = np.hstack([co(TW @ self.R2), lam * e5]) @ Kwi
        res += [(A @ A).ravel(), (A @ C - C @ A).ravel()]
        if self.nd:
            P = np.eye(5, dtype=complex)
            for xi in xis: P = P @ (C - xi * np.eye(5))
            res.append(P.ravel())
        return np.concatenate(res), dict(U=U, Ws=Ws, Qs=Qs, A=A, C=C, xi=xis)

def run():
    d, xp, nd, ns, seed = map(int, sys.argv[1:6])
    rng = np.random.default_rng(seed)
    Pr = Prob(d, xp, nd, rng); n = Pr.n
    def g(y):
        r, _ = Pr.build(y[:n] + 1j * y[n:])
        return np.concatenate([r.real, r.imag])
    for s in range(ns):
        y0 = 0.7 * rng.standard_normal(2 * n)
        try:
            sol = least_squares(g, y0, method='lm', max_nfev=200 * n, xtol=1e-15, ftol=1e-15)
            z = sol.x[:n] + 1j * sol.x[n:]
            r, info = Pr.build(z)
        except Exception as e:
            print(json.dumps(dict(start=s, err=str(e)[:80])), flush=True); continue
        ev = np.linalg.eigvals(info['C']); xs = info['xi']
        sep = min([abs(a - b) for i, a in enumerate(xs) for b in xs[i + 1:]] + [9.9])
        sW = np.linalg.svd(info['Ws'], compute_uv=False)
        sWQ = np.linalg.svd(np.hstack([info['Ws'], info['Qs']]), compute_uv=False)
        sQ = np.linalg.svd(info['Qs'], compute_uv=False)
        rec = dict(start=s, res=float(np.linalg.norm(r)), sepxi=float(sep), sq=[float(a) for a in sQ],
                   sW=[float(a) for a in sW], sWQ=[float(a) for a in sWQ],
                   eig=[[round(e.real, 5), round(e.imag, 5)] for e in ev],
                   condC=float(np.linalg.cond(np.linalg.eig(info['C'])[1])),
                   U=[[[round(a.real, 6), round(a.imag, 6)] for a in col] for col in info['U'].T])
        print(json.dumps(rec), flush=True)

if __name__ == '__main__':
    run()
