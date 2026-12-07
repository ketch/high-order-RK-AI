"""Linear ("word") systems with few stages on a prescribed set of nodes (reflected end block of a method).

System: A lower triangular (n x n), nodes c = A1, first stage explicit at 0.
Requirements, k = front:
  (F)  there is Pi ((k+1) x n) with  Pi w(A,C)1 = coefficients of w(J,t)1  for all words |w| <= k;
  (M)  for each node u in `means` there are weights on the stages at u, sum 1, whose row M_u satisfies
       M_u A = (integral over [0,u]) Pi.   With (F) this gives M_u w1 = w^(u) for |w| <= k+1.
Unknowns: A (row sums eliminated by extra equations), Pi, the weights.  Levenberg-Marquardt, exact Jacobian.
"""
import numpy as np

def lobatto_inner(K, alphas=()):
    """zeros of J_K + sum alphas[i] J_{K-1-i}, shifted Jacobi(1,1), normalized as scipy's jacobi"""
    from numpy.polynomial import polynomial as P
    import scipy.special as sp
    p = np.poly1d(sp.jacobi(K, 1, 1).coef)
    for i, a in enumerate(alphas):
        p = p + a*np.poly1d(sp.jacobi(K-1-i, 1, 1).coef)
    r = np.roots(p.coef)
    assert np.max(np.abs(r.imag)) < 1e-9, "complex nodes"
    return np.sort((r.real+1)/2)

class Core:
    def __init__(self, n, k, label, means, expl=(0,)):
        """label[s]: index of the node of stage s in the array `nodes`; means: node indices with property (M);
        expl: stages with zero diagonal"""
        self.n, self.k, self.label, self.means = n, k, list(label), list(means)
        assert len(label) == n
        self.ent = [(i, j) for i in range(1, n) for j in range(i+1) if not (i == j and i in expl)]
        self.I = np.array([e[0] for e in self.ent]); self.Jx = np.array([e[1] for e in self.ent])
        self.m = len(self.ent)
        self.sup = [[s for s in range(n) if label[s] == u] for u in means]
        self.nw = sum(len(s) for s in self.sup)
        self.N = self.m + (k+1)*n + self.nw
    def unpack(self, x):
        A = np.zeros((self.n, self.n)); A[self.I, self.Jx] = x[:self.m]
        Pi = x[self.m:self.m+(self.k+1)*self.n].reshape(self.k+1, self.n)
        w = x[self.m+(self.k+1)*self.n:]
        return A, Pi, w
    def resjac(self, x, nodes, jac=True, wgt=None):
        n, k, m = self.n, self.k, self.m
        c = np.asarray(nodes)[self.label]
        A, Pi, w = self.unpack(x)
        R, Jc = [], []
        # row sums
        r = A.sum(1)-c
        R.append(r[1:])
        if jac:
            G = np.zeros((n, self.N)); G[self.I, np.arange(m)] = 1; Jc.append(G[1:])
        X = np.ones((1, n)); dX = np.zeros((1, n, m)); q = np.ones(1)
        ar = np.arange(m)
        for j in range(k+1):
            # residual Pi X_w - q e_j, scaled by j! so that the polynomials have size 1
            Y = X@Pi.T; Y[:, j] -= q
            R.append(Y.ravel())
            if jac:
                L = X.shape[0]
                G = np.zeros((L, k+1, self.N))
                G[:, :, :m] = np.einsum('ab,lbm->lam', Pi, dX, optimize=True)
                for a in range(k+1):
                    G[:, a, m+a*n:m+(a+1)*n] = X
                Jc.append(G.reshape(L*(k+1), self.N))
            if j < k:
                XA = X@A.T*(j+1); XC = X*c
                if jac:
                    dA = np.einsum('ab,lbm->lam', A, dX, optimize=True)
                    dA[:, self.I, ar] += X[:, self.Jx]
                    dA *= (j+1)
                    dC = dX*c[None, :, None]
                    dX = np.concatenate([dA, dC])
                X = np.concatenate([XA, XC]); q = np.concatenate([q, q])
        # means
        o = 0
        for u, sup in zip(self.means, self.sup):
            z = nodes[u]
            Iu = np.array([z**(j+1)/(j+1) for j in range(k+1)])
            ws = w[o:o+len(sup)]
            row = np.zeros(n); row[sup] = ws
            R.append(row@A - Iu@Pi); R.append(np.array([ws.sum()-1]))
            if jac:
                G = np.zeros((n+1, self.N))
                G[self.Jx, ar] += row[self.I]
                for a in range(k+1):
                    G[np.arange(n), m+a*n+np.arange(n)] -= Iu[a]
                b0 = m+(k+1)*n+o
                for t, s in enumerate(sup):
                    G[:n, b0+t] = A[s]; G[n, b0+t] = 1
                Jc.append(G)
            o += len(sup)
        R = np.concatenate(R)
        return (R, np.concatenate(Jc)) if jac else R

def lm(f, x, it=300, lam=1e-2, tol=1e-13, verbose=0, stop=None):
    r, J = f(x, True); F = r@r
    for t in range(it):
        H = J.T@J; g = J.T@r; D = np.diag(H).copy()+1e-12
        ok = False
        for _ in range(12):
            try:
                dx = -np.linalg.solve(H+lam*np.diag(D), g)
            except np.linalg.LinAlgError:
                lam *= 10; continue
            rn = f(x+dx, False); Fn = rn@rn
            if np.isfinite(Fn) and Fn < F:
                ok = True; break
            lam *= 4
        if not ok: break
        rel = (F-Fn)/F
        x = x+dx; lam = max(lam/5, 1e-16); r, J = f(x, True); F = Fn
        if verbose and t % verbose == 0: print(t, F**.5, lam, np.abs(x).max(), flush=True)
        if F**.5 < tol: break
        if stop and stop(t, F, rel, x): break
    return x, F**.5

def newton(f, x, it=20):
    """Gauss-Newton with minimum-norm steps (underdetermined consistent systems)"""
    for t in range(it):
        r, J = f(x, True)
        dx = np.linalg.lstsq(J, -r, rcond=1e-11)[0]; x = x+dx
        if np.linalg.norm(r) < 1e-12: break
    return x, np.linalg.norm(f(x, False))
