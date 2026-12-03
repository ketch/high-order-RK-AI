"""High-precision projected search on the 5-dimensional families of 13-stage order-9 methods.

Notation. x = (78 entries of A below the diagonal, row by row; then b), 91 unknowns. r(x) is the
vector of the 486 weighted order-9 residuals gamma(t) b.Phi(t) - 1, J(x) its Jacobian, and
G = {x : r(x) = 0}. P_j x sets b_j and a_ij (i > j) to zero. Then r(P_j x) is the residual of the
12-stage method obtained by deleting stage j (row j of A no longer enters).

Objectives (stage j, 1-based):
  trunc:   F_j(x) = ||r(P_j x)||^2. F_j = 0 on G exactly when deleting stage j leaves a 12-stage
           order-9 method. Unlike the objective below, it cannot be driven to zero by letting row j
           grow while b_j shrinks, because b_j * (row j) stays in F_j.
  weights: phi_j(x) = b_j^2 + sum_{i>j} a_ij^2, as in projected.py (for comparison).

Each step:
  1. chart: split x into 5 held coordinates Z and 86 solved coordinates D. The tangent basis is
     N = [I on Z; -(J_D^T J_D)^{-1} J_D^T J_Z on D], computed at high precision. Z is re-chosen every
     step by QR with column pivoting on an orthonormal basis of N (in floats; only the choice of
     coordinates uses floats).
  2. model: Gauss-Newton for the objective in tangent coordinates z (orthonormalized), trust-region
     step (floats are enough for the step; the point itself stays at high precision).
  3. retraction: Gauss-Newton on the 86 coordinates D, with Z held at the new values, at high
     precision, to max|r| < 2^-(PBITS-60). Fails fast if this does not converge.
  4. accept if the objective decreased.

Arithmetic: fixed point with Python integers (as in khashin_family.py), PBITS bits.

Usage: python3 hp_projected.py {khashin|moenius:K} j {trunc|weights} [maxsteps] [pbits]
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import all_trees, gamma  # noqa: E402
from projected import tr_step  # noqa: E402

S, P = 13, 9
IL = np.tril_indices(S, -1)
M = len(IL[0])            # 78
N = M + S                 # 91
TREES = all_trees(P)
GAM = [gamma(t) for t in TREES]
NAMES = [f"a{i + 1},{j + 1}" for i, j in zip(*IL)] + [f"b{i + 1}" for i in range(S)]
PIDX = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(*IL))}
DATA = os.path.join(HERE, "..", "data")


class Fail(Exception):
    pass


class FP:
    """Fixed-point arithmetic with `bits` fractional bits."""

    def __init__(self, bits):
        self.bits = bits
        self.one = 1 << bits

    def fix(self, q):
        q = Fraction(q)
        return (q.numerator * self.one + q.denominator // 2) // q.denominator

    def flt(self, v):
        return float(Fraction(int(v), self.one))


def residual_and_jacobian(fp, x, want_jac=True):
    """Same algorithm as khashin_family.residual_and_jacobian, with the precision as a parameter."""
    B, ONE = fp.bits, fp.one
    A = np.zeros((S, S), dtype=object)
    A[:] = 0
    A[IL] = x[:M]
    b = x[M:]
    phi, dphi, Aphi, dAphi = {}, {}, {}, {}
    zeroJ = np.zeros((S, N), dtype=object)
    zeroJ[:] = 0

    def get_phi(t):
        if t not in phi:
            v = np.array([ONE] * S, dtype=object)
            dv = zeroJ.copy()
            for u in t:
                w, dw = get_Aphi(u)
                if want_jac:
                    dv = (dv * w[:, None] + v[:, None] * dw) >> B
                v = (v * w) >> B
            phi[t], dphi[t] = v, dv
        return phi[t], dphi[t]

    def get_Aphi(t):
        if t not in Aphi:
            v, dv = get_phi(t)
            w = A.dot(v) >> B
            dw = None
            if want_jac:
                dw = A.dot(dv) >> B
                for (i, j), k in PIDX.items():
                    dw[i, k] += v[j]
            Aphi[t], dAphi[t] = w, dw
        return Aphi[t], dAphi[t]

    r = np.zeros(len(TREES), dtype=object)
    J = np.zeros((len(TREES), N), dtype=object) if want_jac else None
    for n, t in enumerate(TREES):
        v, dv = get_phi(t)
        r[n] = GAM[n] * (b.dot(v) >> B) - ONE
        if want_jac:
            row = GAM[n] * (b.dot(dv) >> B)
            row[M:] += GAM[n] * v
            J[n] = row
    return r, J


def solve_fixed(fp, Mx, rhs):
    """Solve Mx Y = rhs (square, nonsingular; rhs may have several columns) by Gaussian elimination
    with partial pivoting in fixed point. Fails fast on a zero pivot."""
    B = fp.bits
    n = len(Mx)
    rhs = [list(map(int, row)) for row in rhs]
    k_rhs = len(rhs[0])
    Ma = [list(map(int, Mx[i])) + rhs[i] for i in range(n)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(Ma[i][k]))
        if Ma[piv][k] == 0:
            raise Fail("singular normal matrix in chart")
        Ma[k], Ma[piv] = Ma[piv], Ma[k]
        pk = Ma[k][k]
        for i in range(k + 1, n):
            f = (Ma[i][k] << B) // pk
            if f:
                Mi, Mk = Ma[i], Ma[k]
                for jj in range(k, n + k_rhs):
                    Mi[jj] -= (f * Mk[jj]) >> B
    Y = [[0] * k_rhs for _ in range(n)]
    for c in range(k_rhs):
        for i in range(n - 1, -1, -1):
            s = Ma[i][n + c] - sum((Ma[i][jj] * Y[jj][c]) >> B for jj in range(i + 1, n))
            Y[i][c] = (s << B) // Ma[i][i]
    return Y


def load_start(fp, src):
    x = [Fraction(0)] * N
    if src == "khashin":
        for line in open(os.path.join(DATA, "khashin13_order9_refined_S1.txt")):
            f = line.split()
            if not f or f[0] == "#":
                continue
            if f[0] == "a":
                x[PIDX[(int(f[1]) - 1, int(f[2]) - 1)]] = Fraction(f[3])
            elif f[0] == "b":
                x[M + int(f[1]) - 1] = Fraction(f[2])
    else:
        k = int(src.split(":")[1])
        d = json.load(open(os.path.join(DATA, "moenius13_order9_16_embeddings.json")))
        e = [e for e in d["embeddings"] if e["index"] == k]
        assert len(e) == 1
        for name, v in e[0]["coefficients"].items():
            if name[0] == "a":
                i, j = map(int, name[1:].split(","))
                x[PIDX[(i - 1, j - 1)]] = Fraction(v)
            elif name[0] == "b":
                x[M + int(name[1:]) - 1] = Fraction(v)
    return np.array([fp.fix(q) for q in x], dtype=object)


def stage_mask(j):
    idx = [k for k in range(M) if IL[1][k] == j - 1]
    idx.append(M + j - 1)
    return idx


class Chart:
    def __init__(self, fp, Z):
        self.fp = fp
        self.Z = sorted(Z)
        self.D = [k for k in range(N) if k not in self.Z]

    def retract(self, x, maxit=40):
        """Gauss-Newton on D with Z held fixed. Returns (x, r, J, iterations)."""
        fp = self.fp
        tol_bits = 60
        hist = []
        for it in range(maxit):
            r, J = residual_and_jacobian(fp, x)
            rmax = max(abs(int(v)) for v in r)
            hist.append(rmax)
            if rmax == 0 or rmax.bit_length() < tol_bits:
                return x, r, J, it
            if not all(abs(int(v)) < (fp.one << 40) for v in x):
                raise Fail("retraction left the region |x| < 2^40")
            JD = J[:, self.D]
            JtJ = JD.T.dot(JD) >> fp.bits
            Jtr = JD.T.dot(r) >> fp.bits
            dx = solve_fixed(fp, JtJ, [[-int(v)] for v in Jtr])
            x = x.copy()
            for k, d in zip(self.D, dx):
                x[k] += d[0]
        raise Fail(f"retraction did not converge in {maxit} iterations; max|r| history (bits) "
                   f"{[h.bit_length() - fp.bits for h in hist[-6:]]}")

    def tangent(self, J):
        """Tangent basis N (91 x 5, fixed point): identity on Z, solved on D."""
        fp = self.fp
        JD, JZ = J[:, self.D], J[:, self.Z]
        JtJ = JD.T.dot(JD) >> fp.bits
        rhs = -(JD.T.dot(JZ) >> fp.bits)
        Y = solve_fixed(fp, JtJ, rhs.tolist())
        Nt = np.zeros((N, len(self.Z)), dtype=object)
        Nt[:] = 0
        for c, k in enumerate(self.Z):
            Nt[k, c] = fp.one
        for i, k in enumerate(self.D):
            for c in range(len(self.Z)):
                Nt[k, c] = Y[i][c]
        return Nt


def choose_Z(Nf, dim):
    Q, _ = np.linalg.qr(Nf)
    _, _, piv = sla.qr(Q.T, pivoting=True)
    return sorted(int(k) for k in piv[:dim])


def singular_values(fp, J, digits):
    """Singular values of J from the eigenvalues of J^T J, at `digits` digits (slow: ~1 min)."""
    JtJ = J.T.dot(J) >> fp.bits
    with mp.workdps(digits):
        Mmp = mp.matrix([[mp.mpf(int(JtJ[i, j])) / mp.mpf(fp.one) for j in range(N)] for i in range(N)])
        ev = sorted(abs(e) for e in mp.eigsy(Mmp, eigvals_only=True))
        return [mp.sqrt(e) for e in ev]


def main():
    src, j, objective = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    maxsteps = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    bits = int(sys.argv[5]) if len(sys.argv) > 5 else 320
    assert objective in ("trunc", "weights")
    fp = FP(bits)
    mp.mp.dps = int(bits * 0.30103) + 10
    tag = f"{src.replace(':', '')}_j{j}_{objective}"
    outdir = os.path.join(HERE, "hp_out")
    os.makedirs(outdir, exist_ok=True)
    mask = stage_mask(j)
    t0 = time.time()

    x = load_start(fp, src)
    # initial chart from the double-precision null space (only the choice of Z uses it)
    _, J = residual_and_jacobian(fp, x)
    Jd = np.array([[fp.flt(v) for v in row] for row in J])
    _, sv, Vt = np.linalg.svd(Jd)
    Nf = Vt[-5:].T
    chart = Chart(fp, choose_Z(Nf, 5))
    x, r, J, its = chart.retract(x)
    print(f"{tag}: start retracted in {its} GN iterations at {bits} bits; Z = "
          f"{[NAMES[k] for k in chart.Z]}", flush=True)

    def objective_and_model(x, Nt):
        """Value and Gauss-Newton model (m + V z) of the objective in tangent coordinates."""
        if objective == "weights":
            m = np.array([fp.flt(x[k]) for k in mask])
            V = np.array([[fp.flt(Nt[k, c]) for c in range(5)] for k in mask])
            return float(m @ m), m, V
        xp = x.copy()
        for k in mask:
            xp[k] = 0
        rp, Jp = residual_and_jacobian(fp, xp)
        for k in mask:
            Jp[:, k] = 0
        m = np.array([fp.flt(v) for v in rp])
        JN = Jp.dot(Nt) >> fp.bits
        V = np.array([[fp.flt(v) for v in row] for row in JN])
        return float(m @ m), m, V

    def value(x):
        if objective == "weights":
            return sum(fp.flt(x[k]) ** 2 for k in mask)
        xp = x.copy()
        for k in mask:
            xp[k] = 0
        rp, _ = residual_and_jacobian(fp, xp, want_jac=False)
        return float(sum(fp.flt(v) ** 2 for v in rp))

    radius = 0.1
    hist = []
    reason = "maxsteps"
    last_save = time.time()
    for step in range(maxsteps):
        Nt = chart.tangent(J)
        # check that N really spans the tangent space: J N must vanish to working precision
        JN = J.dot(Nt) >> fp.bits
        jn_bits = max(abs(int(v)) for v in JN.ravel()).bit_length() - fp.bits
        if jn_bits > -(fp.bits // 2):
            raise Fail(f"J N is only 2^{jn_bits}; chart is ill-conditioned")
        Nf = np.array([[fp.flt(v) for v in row] for row in Nt])
        # re-choose Z for the next retraction from the current tangent space
        newZ = choose_Z(Nf, 5)
        if newZ != chart.Z:
            chart = Chart(fp, newZ)
            Nt = chart.tangent(J)
            Nf = np.array([[fp.flt(v) for v in row] for row in Nt])
        Qf, Rf = np.linalg.qr(Nf)
        f, m, V = objective_and_model(x, Nt)
        Vq = sla.solve_triangular(Rf, V.T, trans="T").T          # model in orthonormal coords
        grad = float(np.linalg.norm(Vq.T @ m))                    # projected gradient of f/2
        w = tr_step(Vq, m, radius)
        pred = f - float(np.sum((m + Vq @ w) ** 2))
        if step == 0:
            print(f"  start: f {f:.6e}  |proj grad| {grad:.2e}  max|x| "
                  f"{max(abs(fp.flt(v)) for v in x):.3g}", flush=True)
        if pred <= 1e-30 * max(f, 1e-300):
            reason = f"no predicted decrease (|proj grad| {grad:.2e})"
            break
        z = sla.solve_triangular(Rf, w)                          # coefficients of the N columns
        # new values of Z; the retraction then solves for D
        y = x.copy()
        for c, k in enumerate(chart.Z):
            y[k] = x[k] + fp.fix(Fraction(float(z[c])))
        try:
            # predictor: move D along N as well, so that the retraction starts close to G
            for k in chart.D:
                y[k] = x[k] + sum((int(Nt[k, c]) * fp.fix(Fraction(float(z[c])))) >> fp.bits
                                  for c in range(5))
            y, ry, Jy, its = chart.retract(y)
            fn = value(y)
        except Fail as e:
            its, fn = None, np.inf
            failmsg = str(e)
        rho = (f - fn) / pred
        if fn < f:
            x, r, J = y, ry, Jy
            hist.append((step, fn, max(abs(fp.flt(v)) for v in x), grad, radius, its))
            if rho > 0.75 and np.linalg.norm(w) > 0.99 * radius:
                radius = min(2 * radius, 5.0)
            elif rho < 0.25:
                radius /= 4
        else:
            radius /= 4
        if radius < 1e-14:
            reason = f"trust radius below 1e-14 (|proj grad| {grad:.2e})"
            break
        if step % 10 == 0:
            mx = max(abs(fp.flt(v)) for v in x)
            print(f"  step {step:4d}: f {min(f, fn):.6e}  |proj grad| {grad:.2e}  max|x| {mx:.3g}  "
                  f"radius {radius:.1e}  rho {rho:.2f}  GN its {its}  "
                  f"({time.time() - t0:.0f} s)" + ("" if its is not None else f"  [{failmsg}]"),
                  flush=True)
        if time.time() - last_save > 300:
            np.save(os.path.join(outdir, f"x_{tag}.npy"), np.array([str(int(v)) for v in x]))
            np.save(os.path.join(outdir, f"hist_{tag}.npy"), np.array(hist))
            last_save = time.time()
        if min(f, fn) < 1e-60:
            reason = "objective below 1e-60"
            break
    f = value(x)
    print(f"  stop: {reason}", flush=True)
    sv = singular_values(fp, J, 60)
    ratios = [sv[k + 1] / sv[k] for k in range(len(sv) - 1)]
    print(f"  singular values of J at the end, smallest 7: {' '.join(mp.nstr(v, 3) for v in sv[:7])}; "
          f"largest {mp.nstr(sv[-1], 3)}", flush=True)
    xf = [fp.flt(v) for v in x]
    print(f"RESULT {tag}: f {f:.6e}, max|x| {max(map(abs, xf)):.3g}, "
          f"max|stage-j entry| {max(abs(xf[k]) for k in mask):.3g}, steps {len(hist)}, "
          f"sv[5]/sv[4] {mp.nstr(ratios[4], 3)}", flush=True)
    np.save(os.path.join(outdir, f"x_{tag}.npy"), np.array([str(int(v)) for v in x]))
    np.save(os.path.join(outdir, f"hist_{tag}.npy"), np.array(hist))
    with open(os.path.join(outdir, f"x_{tag}.txt"), "w") as fh:
        fh.write(f"# {tag}: final point, {bits}-bit fixed point; f = {f:.6e}\n")
        for k, nm in enumerate(NAMES):
            fh.write(f"{nm} {mp.nstr(mp.mpf(int(x[k])) / mp.mpf(fp.one), int(bits * 0.30103) - 25)}\n")


if __name__ == "__main__":
    try:
        main()
    except Fail as e:
        print(f"FAIL: {e}", flush=True)
        sys.exit(2)
