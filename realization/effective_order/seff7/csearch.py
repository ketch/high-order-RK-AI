"""Complex Levenberg-Marquardt search on the g-form system (qsys.py): are there complex solutions?

Usage: python3 csearch.py s p nstarts seed [d1] [stab] [lin] [real] [scale=x] [iters=n] [fam=name]
Prints one line per start: final max|F|, max|z|, iterations; and a summary.
The system is polynomial with rational coefficients, so F is holomorphic: the Jacobian is the complex derivative
and Gauss-Newton/LM steps are complex least-squares steps.
"""
import sys, os, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qsys import build


class PolySys:
    def __init__(self, eqs, nvar):
        rows, coefs, exps = [], [], []
        for i, q in enumerate(eqs):
            for mon, cf in q.terms():
                rows.append(i); coefs.append(float(cf.numerator) / float(cf.denominator)); exps.append(mon)
        self.rows = np.array(rows); self.coef = np.array(coefs, dtype=complex)
        self.E = np.array(exps, dtype=np.int64)
        self.neq = len(eqs); self.nvar = nvar
        self.maxe = int(self.E.max())
        self.nz = np.nonzero(self.E)  # (term, var) pairs with positive exponent

    def eval(self, z, jac=True):
        T, n = self.E.shape
        pw = np.ones((n, self.maxe + 1), dtype=complex)
        for e in range(1, self.maxe + 1):
            pw[:, e] = pw[:, e - 1] * z
        M = pw[np.arange(n)[None, :], self.E]          # T x n factors
        mon = np.prod(M, axis=1)
        F = np.zeros(self.neq, dtype=complex)
        np.add.at(F, self.rows, self.coef * mon)
        if not jac:
            return F
        # product excluding var k: prefix/suffix products
        pre = np.cumprod(np.hstack([np.ones((T, 1), complex), M[:, :-1]]), axis=1)
        suf = np.cumprod(np.hstack([np.ones((T, 1), complex), M[:, :0:-1]]), axis=1)[:, ::-1]
        t, k = self.nz
        ek = self.E[t, k]
        d = self.coef[t] * ek * pw[k, ek - 1] * pre[t, k] * suf[t, k]
        J = np.zeros((self.neq, n), dtype=complex)
        np.add.at(J, (self.rows[t], k), d)
        return F, J


def lm(sys_, z, iters=300, tol=1e-13):
    F, J = sys_.eval(z)
    f2 = np.vdot(F, F).real
    mu = 1e-3 * max(1.0, np.max(np.abs(J)) ** 2)
    n = len(z)
    for it in range(iters):
        if np.max(np.abs(F)) < tol:
            return z, F, it
        A = np.vstack([J, np.sqrt(mu) * np.eye(n)])
        rhs = np.concatenate([-F, np.zeros(n)])
        dz = np.linalg.lstsq(A, rhs, rcond=None)[0]
        zn = z + dz
        Fn = sys_.eval(zn, jac=False)
        fn2 = np.vdot(Fn, Fn).real
        if np.isfinite(fn2) and fn2 < f2:
            z, F, f2 = zn, Fn, fn2
            F, J = sys_.eval(z)
            mu = max(mu / 3, 1e-15)
        else:
            mu *= 4
            if mu > 1e20:
                break
    return z, F, iters


def main():
    s, p, nst, seed = map(int, sys.argv[1:5])
    opts = sys.argv[5:]
    scale = 1.0; iters = 300
    for o in opts:
        if o.startswith("scale="):
            scale = float(o[6:])
        if o.startswith("iters="):
            iters = int(o[6:])
    fam = None
    for o in opts:
        if o.startswith("fam="):
            from famcount import fams
            fam = fams[o[4:]]
    names, eqs, R, labels, _ = build(s, p, d1="d1" in opts, stab="stab" in opts, lin="lin" in opts, fam=fam)
    S = PolySys(eqs, len(names))
    isg = np.array([nm.startswith("g") for nm in names])
    rng = np.random.default_rng(seed)
    print(f"# s={s} p={p} opts={opts} vars={len(names)} eqs={len(eqs)} terms={len(S.coef)}", flush=True)
    nsol = 0
    t0 = time.time()
    for k in range(nst):
        if "real" in opts:
            z = rng.normal(size=len(names)) * scale + 0j
        else:
            z = (rng.normal(size=len(names)) + 1j * rng.normal(size=len(names))) * scale / np.sqrt(2)
        z[isg] *= 0.01
        z, F, it = lm(S, z, iters=iters)
        r = np.max(np.abs(F)); zmax = np.max(np.abs(z))
        ok = r < 1e-11
        nsol += ok
        im = np.max(np.abs(z.imag))
        print(f"start {k} res {r:.3e} maxabs {zmax:.3e} maximag {im:.3e} it {it} {'SOL' if ok else ''}", flush=True)
        if ok:
            np.save(os.path.join(os.environ.get("CSOUT", "."), f"csol_s{s}p{p}_{'_'.join(o for o in opts if '=' not in o)}_{seed}_{k}.npy"), z)
    print(f"# solutions {nsol}/{nst}, {time.time()-t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
