"""Numerical cross-check (step 3): Taylor coefficients in h of one step of the DECIMAL tableau,
for nonlinear systems in dimension 3 whose right-hand sides contain exp, reciprocals and
products (so elementary differentials of all shapes occur), compared with the exact Taylor
coefficients of the solution (rational arithmetic; y0 = 0).

The method's coefficients are computed in ball arithmetic (python-flint arb, 6144 bits) from the
printed decimals.  For m <= DEG-1 the scaled error |[h^m] y1 - [h^m] y(h)| / max(1, |[h^m] y(h)|)
should be tiny (limited by the rounding of the decimals and the cancellation), and for
m = DEG it should be large.

Usage: python3 taylor.py DECIMALS SEED [DEG] [perturb]   (DEG = highest power of h, default 61)
"""
import sys
import time
from random import Random

from flint import arb, arb_mat, fmpq as Q, ctx

ctx.prec = 6144
T0 = time.time()
DEG = int(sys.argv[3]) if len(sys.argv) > 3 else 61


def load(path):
    n = sum(1 for line in open(path) if line.startswith('b '))
    A = arb_mat(n, n)
    b = arb_mat(1, n)
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            t = line.split()
            if t[0] == 'a':
                A[int(t[1]) - 1, int(t[2]) - 1] = arb(t[3])
            else:
                b[0, int(t[1]) - 1] = arb(t[2])
    return A, b


class Field:
    """Right-hand side f(y) for y in R^3, evaluated coefficient by coefficient on power series.
    f1 = c0 + c1 y2 y3 + 1/(1 + c2 y1 + c3 y3)
    f2 = c4 exp(c5 y1 + c6 y2) + c7 y1 y3
    f3 = c8/(1 + c9 y2) + c10 y1 y2 y3 + c11 exp(c12 y3)
    """

    def __init__(self, seed):
        rng = Random(seed)
        self.c = [Q(rng.choice([-3, -2, -1, 1, 2, 3]), rng.choice([1, 2, 3, 5])) for _ in range(13)]

    def new_state(self, zero):
        return {k: [] for k in ('y1', 'y2', 'y3', 'D1', 'R1', 'S2', 'E2', 'D3', 'R3', 'S3', 'E3', 'P23', 'P13', 'P12', 'P123')}

    @staticmethod
    def conv(a, b, m, zero):
        s = zero
        for j in range(m + 1):
            s += a[j] * b[m - j]
        return s

    def push(self, st, y, m, one, zero, exp0):
        """Append coefficient m of y = (y1, y2, y3) and of the auxiliary series; return [h^m] f."""
        c = self.c
        st['y1'].append(y[0]); st['y2'].append(y[1]); st['y3'].append(y[2])
        y1, y2, y3 = st['y1'], st['y2'], st['y3']
        cv = self.conv
        # D1 = 1 + c2 y1 + c3 y3, R1 = 1/D1
        st['D1'].append((one if m == 0 else zero) + c[2] * y[0] + c[3] * y[2])
        D, R = st['D1'], st['R1']
        R.append(one / D[0] if m == 0 else -sum((D[j] * R[m - j] for j in range(1, m + 1)), zero) / D[0])
        # E2 = exp(S2), S2 = c5 y1 + c6 y2
        st['S2'].append(c[5] * y[0] + c[6] * y[1])
        S, E = st['S2'], st['E2']
        E.append(exp0(S[0]) if m == 0 else sum((j * S[j] * E[m - j] for j in range(1, m + 1)), zero) / m)
        # D3 = 1 + c9 y2, R3 = 1/D3
        st['D3'].append((one if m == 0 else zero) + c[9] * y[1])
        D3, R3 = st['D3'], st['R3']
        R3.append(one / D3[0] if m == 0 else -sum((D3[j] * R3[m - j] for j in range(1, m + 1)), zero) / D3[0])
        # E3 = exp(c12 y3)
        st['S3'].append(c[12] * y[2])
        S3, E3 = st['S3'], st['E3']
        E3.append(exp0(S3[0]) if m == 0 else sum((j * S3[j] * E3[m - j] for j in range(1, m + 1)), zero) / m)
        st['P23'].append(cv(y2, y3, m, zero))
        st['P13'].append(cv(y1, y3, m, zero))
        st['P12'].append(cv(y1, y2, m, zero))
        st['P123'].append(cv(st['P12'], y3, m, zero))
        f1 = (c[0] if m == 0 else zero) + c[1] * st['P23'][m] + R[m]
        f2 = c[4] * E[m] + c[7] * st['P13'][m]
        f3 = c[8] * R3[m] + c[10] * st['P123'][m] + c[11] * E3[m]
        return [f1, f2, f3]


def exact_series(F):
    """[h^m] y(h), m = 0..DEG, for y' = f(y), y(0) = 0, exactly."""
    st = F.new_state(Q(0))
    ys = [[Q(0)] * 3]
    for m in range(DEG):
        fm = F.push(st, ys[m], m, Q(1), Q(0), lambda s: Q(1) if s == 0 else None)
        ys.append([t / (m + 1) for t in fm])
    return ys


def method_series(F, A, b):
    F = Field.__new__(Field)
    F.c = [arb(int(q.p)) / arb(int(q.q)) for q in Field.c_of]
    n = A.nrows()
    zero, one = arb(0), arb(1)
    states = [F.new_state(zero) for _ in range(n)]
    K = arb_mat(n, 3)              # [h^m] k_j, m = 0: k = h f(.) has no h^0 term
    out = []
    for m in range(DEG + 1):
        Y = A * K                  # [h^m] U_j - y0 (y0 = 0)
        out.append([(b * K)[0, i] for i in range(3)])  # [h^m] y1 (y0 = 0)
        if m == DEG:
            break
        Knew = arb_mat(n, 3)
        for j in range(n):
            fm = F.push(states[j], [Y[j, 0], Y[j, 1], Y[j, 2]], m, one, zero,
                        lambda s: arb(1) if s == 0 else s.exp())
            for i in range(3):
                Knew[j, i] = fm[i]
        K = Knew                    # [h^{m+1}] k_j = [h^m] f(U_j)
    return out


def main():
    path, seed = sys.argv[1], int(sys.argv[2])
    A, b = load(path)
    if len(sys.argv) > 4 and sys.argv[4] == 'perturb':
        A[199, 99] += 1
        A[199, 0] -= 1
        print('perturbed a(200,100) += 1, a(200,1) -= 1 (row sum kept)')
    print('[%6.1fs] loaded' % (time.time() - T0), flush=True)
    F = Field(seed)
    ex = exact_series(F)
    Field.c_of = F.c
    me = method_series(F, A, b)
    worst = arb(0)
    first_bad = None
    for m in range(1, DEG + 1):
        err = arb(0)
        for i in range(3):
            t = arb(ex[m][i].p) / arb(ex[m][i].q)
            e = abs(me[m][i] - t) / max(arb(1), abs(t))
            if e.upper() > err.upper():
                err = e
        if m <= DEG - 1 and err.upper() > worst.upper():
            worst = err
        if first_bad is None and err.lower() > arb('1e-30'):
            first_bad = m
        if m >= DEG - 3:
            print(f'  m = {m}: scaled error {err.str(5)}')
    print(f'[{time.time() - T0:6.1f}s] seed {seed}: max scaled error for m <= {DEG - 1}: {worst.str(5)}; '
          f'first m with error > 1e-30: {first_bad}', flush=True)


if __name__ == '__main__':
    main()
