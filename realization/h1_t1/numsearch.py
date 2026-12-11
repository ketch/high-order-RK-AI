r"""numsearch.py: numerical search (over C) for a T1(3) configuration with x' = 1 at degree d.

Reformulation (NOTES.md Section 2, Proposition R): a first block of 4 new stages followed by a down stage with
U = W(4) = <u> exists iff, with Q = Q_1(U), V = W1/Q (dim 5), H0 = image of W in V (a hyperplane), there are
v in V \ H0, lam, such that the maps A, C on V defined by A(w mod Q) = Jw mod Q, A v = 0, C(w mod Q) = tw mod Q,
C v = lam v satisfy A^2 = 0, AC = CA, C diagonalizable (plus W cap Q = U, b = 3, dim Q = 3, no monomial).
By Lemma B, W contains DQ = <u, u', tu'>.  Here W = <u, u', tu', w4, w5> with w4, w5 in a chart of
P_d / DQ (P_d = polynomials of degree <= d vanishing at 0); u = t^2 u_2 + ... + t^d u_d, u_d = 1.
W1 = Q_1(W) must have dimension 8; at d = 7 that is all of P_8.  Unknowns: u_2..u_(d-1), chart coordinates of
(w4, w5), v (4 chart coordinates), lam.  Residuals: A^2, AC - CA (and, for d > 7, the 9th singular value of W1).
Holomorphic formulation; least squares on real and imaginary parts.

usage: python3 -B numsearch.py d nstarts seed [mode]   mode: 'gen' (default) or 'real' (real unknowns only)
Prints candidate solutions (residual < 1e-10) with diagnostics."""
import sys, json
import numpy as np
from scipy.optimize import least_squares

def Jm(D):
    """matrix of J on coefficient vectors of length D (index = degree), result truncated to length D"""
    M = np.zeros((D, D), dtype=complex)
    for j in range(D - 1): M[j + 1, j] = 1.0 / (j + 1)
    return M
def Tm(D):
    M = np.zeros((D, D), dtype=complex)
    for j in range(D - 1): M[j + 1, j] = 1.0
    return M
def Dm(D):
    M = np.zeros((D, D), dtype=complex)
    for j in range(1, D): M[j - 1, j] = j
    return M

class Setup:
    def __init__(self, d, rng):
        self.d = d; self.D = d + 2                      # coefficient vectors index 0..d+1
        D = self.D
        self.J = Jm(D); self.T = Tm(D); self.Dd = Dm(D)
        self.G = rng.standard_normal((D, 4)) + 1j * rng.standard_normal((D, 4))   # chart complement for W/DQ
        self.G[0, :] = 0; self.G[d + 1, :] = 0                                      # in P_d
        self.E = rng.standard_normal((D, D)) + 1j * rng.standard_normal((D, D))    # complement for the quotient by Q
        self.nv = rng.standard_normal(5) + 1j * rng.standard_normal(5)
        self.Nv = rng.standard_normal((5, 4)) + 1j * rng.standard_normal((5, 4))
        self.nunk = (d - 2) + 4 + 4 + 1
        self.ndiag = 0
    def build(self, z):
        d, D = self.d, self.D
        u = np.zeros(D, dtype=complex); u[2:d] = z[:d - 2]; u[d] = 1.0
        k = d - 2
        a = z[k:k + 4]; k += 4
        c = z[k:k + 4]; k += 4
        lam = z[k]
        up = self.Dd @ u; tup = self.T @ up
        w4 = self.G[:, 0] + a[0] * self.G[:, 2] + a[1] * self.G[:, 3]
        w5 = self.G[:, 1] + a[2] * self.G[:, 2] + a[3] * self.G[:, 3]
        Wb = np.stack([up, tup, w4, w5], axis=1)       # basis of W/U (columns), polys in P_d
        Q = np.stack([u, self.J @ u, self.T @ u], axis=1)   # D x 3
        return u, Wb, Q, lam, c
    def quot(self, Q):
        """holomorphic quotient map P_(d+1) -> C^(dim): coordinates along the complement E[:, :n] after removing Q.
        ambient: indices 1..d+1 (dimension d+1); V = ambient / Q has dimension d+1-3."""
        D = self.D
        amb = np.eye(D, dtype=complex)[:, 1:]          # D x (d+1)
        n = (self.d + 1) - 3
        Eb = amb @ self.E[1:, :n] if False else self.E[:, :n].copy()
        Eb[0, :] = 0
        M = np.hstack([Q, Eb])[1:, :]                  # (d+1) x (d+1)
        Minv = np.linalg.inv(M)
        return lambda X: (Minv @ X[1:])[3:]
    def resid(self, z, full=False):
        u, Wb, Q, lam, c = self.build(z)
        pi = self.quot(Q)
        JW = self.J @ Wb; TW = self.T @ Wb
        H = pi(Wb)                                     # n x 4 (n = d - 2)
        n = H.shape[0]
        out = []
        if n == 5:
            v = self.nv + self.Nv @ c
            Mb = np.hstack([H, v[:, None]])
            Mi = np.linalg.inv(Mb)
            A = np.hstack([pi(JW), np.zeros((5, 1))]) @ Mi
            C = np.hstack([pi(TW), lam * v[:, None]]) @ Mi
            out = [(A @ A).ravel(), (A @ C - C @ A).ravel()]
            if self.ndiag:
                xs = z[self.nunk:self.nunk + self.ndiag]
                Pm = np.eye(5, dtype=complex)
                for xi in xs: Pm = Pm @ (C - xi * np.eye(5))
                out.append(Pm.ravel())
        else:
            raise ValueError('only d = 7 (W1 = P_8) implemented')
        r = np.concatenate(out)
        if full: return r, dict(u=u, Wb=Wb, Q=Q, A=A, C=C, v=v, lam=lam, H=H)
        return r

def realify(f, n):
    def g(y):
        z = y[:n] + 1j * y[n:]
        r = f(z)
        return np.concatenate([r.real, r.imag])
    return g

def diagnostics(S, z):
    r, info = S.resid(z, full=True)
    u, Wb, Q, A, C, lam = info['u'], info['Wb'], info['Q'], info['A'], info['C'], info['lam']
    W = np.hstack([u[:, None], Wb])
    sv = lambda M: np.linalg.svd(M, compute_uv=False)
    W1 = np.hstack([W, S.J @ W, S.T @ W])
    ev = np.linalg.eigvals(C)
    # diagonalizability: rank of C - ev_i I for clusters
    out = dict(res=float(np.linalg.norm(r)), u=[complex(a) for a in u],
               svW=[float(a) for a in sv(W)[-2:]], svWQ=[float(a) for a in sv(np.hstack([W, Q]))[-3:]],
               svW1=[float(a) for a in sv(W1)[7:9]] if W1.shape[1] >= 9 else None,
               rankA=[float(a) for a in sv(A)], eigC=[complex(a) for a in ev], lam=complex(lam),
               condC=float(np.linalg.cond(np.linalg.eig(C)[1])))
    return out

def main():
    d = int(sys.argv[1]); ns = int(sys.argv[2]); seed = int(sys.argv[3]); mode = sys.argv[4] if len(sys.argv) > 4 else 'gen'
    rng = np.random.default_rng(seed)
    S = Setup(d, rng)
    if mode.startswith('diag'): S.ndiag = int(mode[4:])
    n = S.nunk + S.ndiag
    best = []
    for s in range(ns):
        if mode == 'real':
            f = lambda y: S.resid(y.astype(complex)).real
            y0 = rng.standard_normal(n)
            try: sol = least_squares(lambda y: np.concatenate([S.resid(y.astype(complex)).real, S.resid(y.astype(complex)).imag]), y0, method='lm', max_nfev=4000)
            except Exception as e: continue
            z = sol.x.astype(complex)
        else:
            g = realify(S.resid, n)
            y0 = rng.standard_normal(2 * n)
            try: sol = least_squares(g, y0, method='lm', max_nfev=4000)
            except Exception as e: continue
            z = sol.x[:n] + 1j * sol.x[n:]
        try: dg = diagnostics(S, z)
        except Exception as e: continue
        if S.ndiag: rec0 = dict(xis=[[round(a.real, 6), round(a.imag, 6)] for a in z[S.nunk:]])
        else: rec0 = {}
        rec = dict(start=s, **rec0, cost=float(sol.cost), **{k: v for k, v in dg.items() if k in ('res', 'svW', 'svWQ', 'rankA', 'condC')})
        rec['eigC'] = [[round(a.real, 6), round(a.imag, 6)] for a in dg['eigC']]
        rec['u'] = [[round(a.real, 8), round(a.imag, 8)] for a in dg['u']]
        print(json.dumps(rec), flush=True)

if __name__ == '__main__':
    main()
