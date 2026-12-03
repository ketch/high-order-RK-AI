"""Spine system Sp(p,s) restricted to the branch c_s = 1 and D(1): b^T A = b^T (I - C).

Why this branch (own derivation, checked numerically on Sp(8,11) solutions; see REPORT.md):
if c_s = 1, then b_hat = (b^T A)_{1..s-1} and b_bar = (b (1-c))_{1..s-1} satisfy the same linear
equations beta . 1 = 1/2, beta . v_w = phi(Aw) for |w| <= p-3 (Butcher 1965 Lemmas 2 and 3 restricted
to spine trees).  So D(1) holds unless {1} U {v_w|_{1..s-1} : |w| <= p-3} fails to span R^{s-1}.

Under D(1), every condition whose leftmost letter is A follows from lower ones
(b^T A u c = b^T u c - b^T C u c), so Sp(p,s) <=> D(1) and b^T c = 1/2 and b^T C u c = phi(Cu)
for |u| <= p-3.  D(1) with c_s = 1 fixes b by back substitution from beta = b_s:
    b_j = (sum_{i>j} b_i a_ij) / (1 - c_j),  j = s-1, ..., 2   (b_1 is irrelevant).
Unknowns theta = [c_2..c_{s-1}, a_ij (2<=j<i<=s), beta]: (s-2) + (s-1)(s-2)/2 + 1.
Equations: 2^{p-2} (empty word plus words starting with C, lengths 1..p-2).
"""
import numpy as np
from spinejit import Spine


class D1Sys:
    def __init__(self, s, p):
        self.s, self.p = s, p
        self.sp = Spine(s, p)
        sp = self.sp
        # rows to keep: empty word (index 0) and words whose last-applied letter is C
        self.rows = np.array([0] + [w for w in range(1, sp.nw) if sp.op[w] == 1])
        self.nc = s - 1; self.M = (s - 1) * (s - 2) // 2
        self.ntheta = (s - 2) + self.M + 1

    def x_of(self, th):
        """reduced Spine x (c_2..c_s, a, b_2..b_s) and db/dtheta."""
        s = self.s; nc = self.nc; M = self.M
        c = np.zeros(s); c[1:s - 1] = th[:s - 2]; c[s - 1] = 1.0
        A = np.zeros((s, s)); q = s - 2
        for i in range(2, s):
            A[i, 1:i] = th[q:q + i - 1]; q += i - 1
        beta = th[-1]
        nt = self.ntheta
        b = np.zeros(s); db = np.zeros((s, nt))
        b[s - 1] = beta; db[s - 1, -1] = 1.0
        # column index of a_ij in theta: (s-2) + (i-2)(i-1)/2 + (j-1) for 0-based i>=2, j>=1
        for j in range(s - 2, 0, -1):
            den = 1.0 - c[j]
            num = 0.0; dnum = np.zeros(nt)
            for i in range(j + 1, s):
                num += b[i] * A[i, j]
                dnum += db[i] * A[i, j]
                dnum[(s - 2) + (i - 2) * (i - 1) // 2 + (j - 1)] += b[i]
            b[j] = num / den
            db[j] = dnum / den
            db[j, j - 1] += num / den ** 2  # d/dc_j of num/(1-c_j)
        x = np.concatenate([c[1:], th[s - 2:s - 2 + M], b[1:]])
        return x, db

    def resjac(self, th):
        s = self.s; nc = self.nc; M = self.M
        x, db = self.x_of(th)
        r, J = self.sp(x)
        rows = self.rows
        rr = r[rows].copy()
        Jx = J[rows]            # d r / d x  (x = c_2..c_s, a, b_2..b_s)
        # chain rule: x depends on theta: c_2..c_{s-1} = theta[:s-2]; c_s fixed; a = theta[s-2:-1]; b(theta)
        Jt = np.zeros((len(rows), self.ntheta))
        Jt[:, :s - 2] = Jx[:, :s - 2]
        Jt[:, s - 2:s - 2 + M] = Jx[:, nc:nc + M]
        Jt += Jx[:, nc + M:] @ db[1:]
        return rr, Jt

    def res(self, th):
        x, _ = self.x_of(th)
        return self.sp.res(x)[self.rows]

    def theta_from_x(self, x):
        s = self.s; M = self.M
        A, b, c = self.sp.to_full(x)
        return np.concatenate([c[1:s - 1], x[s - 1:s - 1 + M], [b[-1]]])


if __name__ == "__main__":
    # self-test: Jacobian by central differences, and equivalence with full Sp on a D(1) point
    rng = np.random.default_rng(0)
    for s, p in ((8, 7), (12, 9)):
        D = D1Sys(s, p)
        th = rng.uniform(0, 1, D.ntheta); th[:s - 2] = np.sort(rng.uniform(0.05, 0.9, s - 2))
        r, J = D.resjac(th); h = 1e-6; Jfd = np.zeros_like(J)
        for k in range(len(th)):
            tp = th.copy(); tp[k] += h; tm = th.copy(); tm[k] -= h
            Jfd[:, k] = (D.res(tp) - D.res(tm)) / (2 * h)
        x, _ = D.x_of(th); A, b, c = D.sp.to_full(x)
        d1 = (b @ A - b * (1 - c))[1:]  # stage 1 component involves b_1 (irrelevant)
        print(f"(s={s},p={p}) eqs={len(D.rows)} unknowns={D.ntheta}: Jac FD rel.err {np.abs(J-Jfd).max()/np.abs(J).max():.1e}; D(1) defect (stages>=2) {np.abs(d1).max():.1e}")
