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

import flint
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


def normal_solve(fp, JD, B):
    """Fixed-point solution Y of (JD^T JD) Y = -JD^T B, where JD and B (2-D) are fixed-point
    integer arrays. The products are exact (flint fmpz_mat); the solve is an arb_mat solve at
    bits+128 bits of working precision ("approx" algorithm: floating point without error bounds)."""
    F = flint.fmpz_mat(JD.tolist())
    Ft = F.transpose()
    G = Ft * F
    H = Ft * flint.fmpz_mat(B.tolist())
    with flint.ctx.workprec(fp.bits + 128):
        Y = flint.arb_mat(G).solve(-flint.arb_mat(H) * flint.arb(2) ** fp.bits, algorithm="approx")
        return [[int((Y[i, c]).mid().floor().unique_fmpz()) for c in range(Y.ncols())]
                for i in range(Y.nrows())]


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

    def chord_operator(self, J):
        """K = (J_D^T J_D)^{-1} J_D^T (true units), as an arb_mat, so that the Gauss-Newton
        correction on D for a fixed-point residual r is -K r (fixed point)."""
        F = flint.fmpz_mat(J[:, self.D].tolist())
        Ft = F.transpose()
        with flint.ctx.workprec(self.fp.bits + 128):
            return flint.arb_mat(Ft * F).solve(flint.arb_mat(Ft) * flint.arb(2) ** self.fp.bits,
                                                algorithm="approx")

    def retract(self, x, J0=None, maxit=150):
        """Chord method on D with Z held fixed. The Gauss-Newton operator is formed from J0 (the
        Jacobian at the point we stepped from) and refreshed at the current point when the residual
        falls by less than a factor 4 in one iteration. A chord step that increased the residual is
        undone before the refresh; a step taken with a freshly formed operator is plain Gauss-Newton
        and is always kept. Returns (x, r, J, (iterations, refreshes)), with J at the returned point."""
        fp = self.fp
        tol_bits = 60
        if J0 is None:
            _, J0 = residual_and_jacobian(fp, x)
        K = self.chord_operator(J0)
        fresh = J0 is None
        prev = None                      # (x, r, rmax) before the last step
        refreshes = 0
        for it in range(maxit):
            r, _ = residual_and_jacobian(fp, x, want_jac=False)
            rmax = max(abs(int(v)) for v in r)
            if rmax == 0 or rmax.bit_length() < tol_bits:
                r, J = residual_and_jacobian(fp, x)
                return x, r, J, (it, refreshes)
            if not all(abs(int(v)) < (fp.one << 40) for v in x):
                raise Fail("retraction left the region |x| < 2^40")
            if prev is not None and 4 * rmax > prev[2]:
                if rmax > prev[2] and not fresh:
                    x, r, rmax = prev
                _, Jx = residual_and_jacobian(fp, x)
                K = self.chord_operator(Jx)
                refreshes += 1
                fresh = True
                if refreshes > 40:
                    raise Fail("retraction needed more than 40 Jacobian refreshes")
            else:
                fresh = False
            prev = (x, r, rmax)
            with flint.ctx.workprec(fp.bits + 128):
                dx = K * flint.arb_mat([[int(v)] for v in r])
                dx = [int(dx[i, 0].mid().floor().unique_fmpz()) for i in range(len(self.D))]
            x = x.copy()
            for k, d in zip(self.D, dx):
                x[k] -= d
        raise Fail(f"retraction did not converge in {maxit} iterations ({refreshes} Jacobian refreshes)")

    def tangent(self, J):
        """Tangent basis N (91 x 5, fixed point): identity on Z, solved on D."""
        fp = self.fp
        Y = normal_solve(fp, J[:, self.D], J[:, self.Z])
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


def singular_values(fp, J, digits=None):
    """Singular values of J (ascending, as mpf) from the eigenvalues of J^T J, computed by flint's
    approximate eigenvalue routine at 2*bits+64 bits (J^T J is formed exactly). `digits` is unused
    and kept for the call signature."""
    FJ = flint.fmpz_mat(J.tolist())
    with flint.ctx.workprec(2 * fp.bits + 64):
        G = flint.arb_mat(FJ.transpose() * FJ) * flint.arb(2) ** (-2 * fp.bits)
        ev = flint.acb_mat(G).eig(algorithm="approx")
        ev = sorted(abs(e.real.mid()) for e in ev)
        return [mp.sqrt(mp.mpf(e.mid().str(40, radius=False))) for e in ev]


def to_float(fp, x):
    return np.array([float(int(v)) for v in x]) * 2.0 ** -fp.bits


def to_fixed(fp, v):
    return int(round(float(v) * 2.0 ** fp.bits))


class Hybrid:
    """Float Jacobians (rkjit, about 0.2 ms) with fixed-point residuals (about 8 ms).

    The steps and tangent spaces only need modest accuracy, because the retraction drives the
    high-precision residual to 2^-(bits-60) whatever Jacobian it uses. A float Jacobian makes the
    retraction converge linearly with rate about cond(J_D) * 1e-16; if it falls by less than a
    factor 4 three times in a row, the retraction switches to the exact Jacobian (Chart.retract)."""

    def __init__(self, fp):
        from rkjit import TriJac
        self.fp = fp
        self.tj = TriJac(S, P)

    def jac(self, x):
        _, J = self.tj(to_float(self.fp, x))
        return J.copy()

    def tangent(self, chart, Jf):
        Nf = np.zeros((N, 5))
        for c, k in enumerate(chart.Z):
            Nf[k, c] = 1.0
        Nf[chart.D] = np.linalg.lstsq(Jf[:, chart.D], -Jf[:, chart.Z], rcond=None)[0]
        return Nf

    def retract(self, chart, y, maxit=200):
        fp = self.fp
        prev, slow, nexact = None, 0, 0
        for it in range(maxit):
            r, _ = residual_and_jacobian(fp, y, want_jac=False)
            rmax = max(abs(int(v)) for v in r)
            if rmax == 0 or rmax.bit_length() < 60:
                return y, (it, nexact)
            if not all(abs(int(v)) < (fp.one << 40) for v in y):
                raise Fail("retraction left the region |x| < 2^40")
            slow = slow + 1 if prev is not None and 4 * rmax > prev else 0
            prev = rmax
            if slow >= 3:
                _, Jx = residual_and_jacobian(fp, y)
                dx = [-d[0] for d in normal_solve(fp, Jx[:, chart.D], r[:, None])]
                nexact += 1
                if nexact > 30:
                    raise Fail("retraction needed more than 30 exact Gauss-Newton steps")
            else:
                Jf = self.jac(y)
                dxf = np.linalg.lstsq(Jf[:, chart.D], to_float(fp, r), rcond=None)[0]
                dx = [to_fixed(fp, v) for v in dxf]
            y = y.copy()
            for k, d in zip(chart.D, dx):
                y[k] -= d
        raise Fail(f"retraction did not converge in {maxit} iterations ({nexact} exact steps)")


def main():
    src, j, objective = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    maxsteps = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    bits = int(sys.argv[5]) if len(sys.argv) > 5 else 320
    check_every = int(sys.argv[6]) if len(sys.argv) > 6 else 100
    assert objective in ("trunc", "weights")
    fp = FP(bits)
    mp.mp.dps = int(bits * 0.30103) + 10
    tag = f"{src.replace(':', '')}_j{j}_{objective}"
    outdir = os.path.join(HERE, "hp_out")
    os.makedirs(outdir, exist_ok=True)
    mask = stage_mask(j)
    t0 = time.time()
    hy = Hybrid(fp)

    def truncated(x):
        xp = x.copy()
        for k in mask:
            xp[k] = 0
        return xp

    def value(x):
        if objective == "weights":
            return float(np.sum(to_float(fp, [x[k] for k in mask]) ** 2))
        rp, _ = residual_and_jacobian(fp, truncated(x), want_jac=False)
        return float(np.sum(to_float(fp, rp) ** 2))

    def model(x, Nf, exact=False):
        """Gauss-Newton model m + V z of the objective in the coordinates of the columns of Nf.
        exact=True uses the high-precision Jacobian (for checks)."""
        if objective == "weights":
            m = to_float(fp, [x[k] for k in mask])
            return m, Nf[mask]
        xp = truncated(x)
        rp, Jp = residual_and_jacobian(fp, xp, want_jac=exact)
        if exact:
            Jp = np.array([to_float(fp, row) for row in Jp])
        else:
            Jp = hy.jac(xp)
        Jp[:, mask] = 0.0
        return to_float(fp, rp), Jp @ Nf

    def proj_grad(m, V, Nf):
        Qf, Rf = np.linalg.qr(Nf)
        Vq = sla.solve_triangular(Rf, V.T, trans="T").T
        return Qf, Rf, Vq, float(np.linalg.norm(Vq.T @ m))

    def check(x, chart, label):
        """High-precision check: singular values of J, exact tangent space, and the projected
        gradient from exact Jacobians compared with the float one."""
        tc = time.time()
        _, J = residual_and_jacobian(fp, x)
        sv = singular_values(fp, J)
        Nt = chart.tangent(J)
        JN = J.dot(Nt) >> fp.bits
        jn_bits = max(abs(int(v)) for v in JN.ravel()).bit_length() - fp.bits
        Ne = np.array([to_float(fp, row) for row in Nt])
        m, V = model(x, Ne, exact=True)
        ge = proj_grad(m, V, Ne)[3]
        mf, Vf = model(x, hy.tangent(chart, hy.jac(x)))
        gf = proj_grad(mf, Vf, hy.tangent(chart, hy.jac(x)))[3]
        nnull = sum(1 for v in sv if v < sv[-1] * mp.mpf(2) ** (-(fp.bits // 2)))
        print(f"  check {label}: null dim {nnull}  sv[4] {mp.nstr(sv[4], 3)}  sv[5] {mp.nstr(sv[5], 3)}  "
              f"sv[-1] {mp.nstr(sv[-1], 3)}  |J N| 2^{jn_bits}  proj grad exact {ge:.3e} "
              f"float {gf:.3e}  ({time.time() - tc:.1f} s)", flush=True)
        if jn_bits > -(fp.bits // 2):
            raise Fail(f"J N is only 2^{jn_bits}; chart is ill-conditioned")
        return sv, ge, nnull

    x = load_start(fp, src)
    Jf = hy.jac(x)
    _, _, Vt = np.linalg.svd(Jf)
    chart = Chart(fp, choose_Z(Vt[-5:].T, 5))
    x, its = hy.retract(chart, x)
    print(f"{tag}: start retracted in {its} iterations at {bits} bits; Z = "
          f"{[NAMES[k] for k in chart.Z]}", flush=True)
    check(x, chart, "start")

    radius = 0.1
    hist = []
    reason = "maxsteps"
    last_save = time.time()
    for step in range(maxsteps):
        Jf = hy.jac(x)
        Nf = hy.tangent(chart, Jf)
        newZ = choose_Z(Nf, 5)
        if newZ != chart.Z:
            chart = Chart(fp, newZ)
            Nf = hy.tangent(chart, Jf)
        f = value(x)
        m, V = model(x, Nf)
        Qf, Rf, Vq, grad = proj_grad(m, V, Nf)
        w = tr_step(Vq, m, radius)
        pred = f - float(np.sum((m + Vq @ w) ** 2))
        if step == 0:
            print(f"  start: f {f:.6e}  |proj grad| {grad:.2e}  max|x| "
                  f"{np.max(np.abs(to_float(fp, x))):.3g}", flush=True)
        if pred <= 1e-30 * max(f, 1e-300):
            reason = f"no predicted decrease (|proj grad| {grad:.2e})"
            break
        dxf = Nf @ sla.solve_triangular(Rf, w)
        y = x.copy()
        for k in range(N):
            y[k] += to_fixed(fp, dxf[k])
        failmsg = ""
        try:
            y, its = hy.retract(chart, y)
            fn = value(y)
        except Fail as e:
            its, fn, failmsg = None, np.inf, str(e)
        rho = (f - fn) / pred
        if fn < f:
            x = y
            hist.append((step, fn, float(np.max(np.abs(to_float(fp, x)))), grad, radius, its[0], its[1]))
            if rho > 0.75 and np.linalg.norm(w) > 0.99 * radius:
                radius = min(2 * radius, 5.0)
            elif rho < 0.25:
                radius /= 4
        else:
            radius /= 4
        if radius < 1e-14:
            reason = f"trust radius below 1e-14 (|proj grad| {grad:.2e})"
            break
        if step % 20 == 0:
            print(f"  step {step:4d}: f {min(f, fn):.6e}  |proj grad| {grad:.2e}  "
                  f"max|x| {np.max(np.abs(to_float(fp, x))):.3g}  radius {radius:.1e}  rho {rho:.2f}  "
                  f"its {its}  ({time.time() - t0:.0f} s)" + (f"  [{failmsg}]" if failmsg else ""),
                  flush=True)
        if check_every and step % check_every == check_every - 1:
            if check(x, chart, f"step {step}")[2] != 5:
                # fail fast: the 5-coordinate chart (and so every float step) assumes rank 86
                reason = "null dimension of J is no longer 5: the point is singular or on another component"
                break
        if time.time() - last_save > 300:
            np.save(os.path.join(outdir, f"x_{tag}.npy"), np.array([str(int(v)) for v in x]))
            np.save(os.path.join(outdir, f"hist_{tag}.npy"), np.array(hist))
            last_save = time.time()
        if min(f, fn) < 1e-60:
            reason = "objective below 1e-60"
            break
    f = value(x)
    print(f"  stop: {reason}", flush=True)
    sv, ge, nnull = check(x, chart, "end")
    xf = to_float(fp, x)
    print(f"RESULT {tag}: f {f:.6e}, max|x| {np.max(np.abs(xf)):.3g}, "
          f"max|stage-j entry| {np.max(np.abs(xf[mask])):.3g}, steps {len(hist)}, "
          f"proj grad (exact) {ge:.3e}, null dim {nnull}, sv[5]/sv[4] {mp.nstr(sv[5] / sv[4], 3)}"
          + ("" if nnull == 5 else "  [WARNING: null dimension is not 5, so the chart and the stopping test are invalid here]"),
          flush=True)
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
