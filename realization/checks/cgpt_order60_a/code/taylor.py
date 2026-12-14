"""Taylor (power series in h) test of a tableau file on coupled nonlinear systems, in arb.

Usage: python3 taylor.py TABLEAU_FILE [PREC_BITS] [MAXDEG] [--perturb i j delta] [--systems S1,S2,S3]
Reads 'a i j value' / 'b i value' lines (decimal or p/q); missing entries are zero.
For y' = f(y), y(0) = y0, the exact solution has y_m = [h^{m-1}] f(y(h)) / m.  The method gives
y1(h) = y0 + sum_j b_j k_j(h), k_j = h f(U_j), U_i = y0 + sum_j a_ij k_j.  We compare the
coefficients of h^m, m = 1..MAXDEG (default 51), with arb enclosures.
Systems (dimension 3, vertices with any number of children occur through products, 1/(.), exp):
  S1: f = (1 + y2 y3 - y1^3/2,  y1 y3 - 2 y2^2 + 1/3,  y2 - y1 y2 y3)
  S2: f = (1/(1 + y1 + 2 y2),  y1 y3 - y2,  1/((1 + y1 + 2 y2)(1 + y3)))
  S3: f = (exp(y2) - y3,  y1 y3 + 1/5,  1/(2 + y1^2))
"""
import sys
import time

from flint import arb, arb_mat, ctx, fmpq


class Ser:
    """Lazily computed power series; coefficients cached."""
    def __init__(self):
        self.c = []

    def coef(self, n):
        while len(self.c) <= n:
            self.c.append(self._next(len(self.c)))
        return self.c[n]


class Var(Ser):
    def _next(self, n):
        raise RuntimeError("coefficient %d of a variable not yet set" % n)


class Const(Ser):
    def __init__(self, v):
        super().__init__(); self.v = v

    def _next(self, n):
        return self.v if n == 0 else arb(0)


class Add(Ser):
    def __init__(self, *terms):          # terms: (scalar, series)
        super().__init__(); self.t = terms

    def _next(self, n):
        s = arb(0)
        for a, x in self.t:
            s += a * x.coef(n)
        return s


class Mul(Ser):
    def __init__(self, x, y):
        super().__init__(); self.x, self.y = x, y

    def _next(self, n):
        s = arb(0)
        for k in range(n + 1):
            s += self.x.coef(k) * self.y.coef(n - k)
        return s


class Recip(Ser):
    def __init__(self, g):
        super().__init__(); self.g = g

    def _next(self, n):
        if n == 0:
            return 1 / self.g.coef(0)
        s = arb(0)
        for k in range(1, n + 1):
            s += self.g.coef(k) * self.coef(n - k)
        return -s / self.g.coef(0)


class Exp(Ser):
    def __init__(self, g):
        super().__init__(); self.g = g

    def _next(self, n):
        if n == 0:
            return self.g.coef(0).exp()
        s = arb(0)
        for k in range(1, n + 1):
            s += k * self.g.coef(k) * self.coef(n - k)
        return s / n


def q(a, b=1):
    return arb(fmpq(a, b))


def system(name, y):
    y1, y2, y3 = y
    one = Const(arb(1))
    if name == "S1":
        return [Add((q(1), one), (q(1), Mul(y2, y3)), (q(-1, 2), Mul(y1, Mul(y1, y1)))),
                Add((q(1), Mul(y1, y3)), (q(-2), Mul(y2, y2)), (q(1, 3), one)),
                Add((q(1), y2), (q(-1), Mul(y1, Mul(y2, y3))))]
    if name == "S2":
        r = Recip(Add((q(1), one), (q(1), y1), (q(2), y2)))
        return [r, Add((q(1), Mul(y1, y3)), (q(-1), y2)),
                Mul(r, Recip(Add((q(1), one), (q(1), y3))))]
    if name == "S3":
        return [Add((q(1), Exp(y2)), (q(-1), y3)), Add((q(1), Mul(y1, y3)), (q(1, 5), one)),
                Recip(Add((q(2), one), (q(1), Mul(y1, y1))))]
    raise ValueError(name)


# initial values (converted to arb at run time, after the precision is set)
Y0Q = {"S1": ((1, 3), (-2, 7), (1, 2)), "S2": ((1, 5), (1, 4), (-1, 3)), "S3": ((-1, 2), (1, 6), (2, 9))}


def parse(v):
    if "/" in v:
        a, b = v.split("/")
        return arb(fmpq(int(a), int(b)))
    return arb(v)


def load(path, perturb):
    entries, s = {}, 0
    for line in open(path):
        line = line.split("#")[0].split()
        if not line:
            continue
        if line[0] == "a":
            i, j = int(line[1]), int(line[2]); entries[("a", i, j)] = line[3]; s = max(s, i, j)
        elif line[0] == "b":
            i = int(line[1]); entries[("b", i)] = line[2]; s = max(s, i)
        else:
            raise ValueError(line)
    A = arb_mat(s, s)
    b = arb_mat(1, s)
    for k, v in entries.items():
        if k[0] == "a":
            A[k[1] - 1, k[2] - 1] = parse(v)
        else:
            b[0, k[1] - 1] = parse(v)
    for i, j, d in perturb:
        A[i - 1, j - 1] += arb(fmpq(*map(int, d.split("/"))) if "/" in d else fmpq(int(d)))
    for i in range(s):
        for j in range(i, s):
            assert A[i, j] == 0, "not explicit"
    return A, b, s


def run(A, b, s, name, maxdeg):
    dim = 3
    y0 = [q(*t) for t in Y0Q[name]]
    # exact solution series
    ys = [Var() for _ in range(dim)]
    f = system(name, ys)
    for i in range(dim):
        ys[i].c.append(y0[i])
    for m in range(1, maxdeg + 1):
        vals = [f[i].coef(m - 1) / m for i in range(dim)]
        for i in range(dim):
            ys[i].c.append(vals[i])
    # stages, degree by degree
    U = [[Var() for _ in range(dim)] for _ in range(s)]
    F = [system(name, U[i]) for i in range(s)]
    for i in range(s):
        for d in range(dim):
            U[i][d].c.append(y0[d])
    out = []
    for m in range(1, maxdeg + 1):
        K = arb_mat([[F[i][d].coef(m - 1) for d in range(dim)] for i in range(s)])   # [h^m] k_i
        Um = A * K
        for i in range(s):
            for d in range(dim):
                U[i][d].c.append(Um[i, d])
        y1 = b * K
        err = max(abs(y1[0, d] - ys[d].coef(m)) / max(arb(1), abs(ys[d].coef(m))) for d in range(dim))
        out.append(err)
    return out


def main():
    args = sys.argv[1:]
    perturb = []
    while "--perturb" in args:
        k = args.index("--perturb")
        perturb.append((int(args[k + 1]), int(args[k + 2]), args[k + 3]))
        del args[k:k + 4]
    systems = ("S1", "S2", "S3")
    if "--systems" in args:
        k = args.index("--systems")
        systems = tuple(args[k + 1].split(","))
        del args[k:k + 2]
    path = args[0]
    ctx.prec = int(args[1]) if len(args) > 1 else 4096
    maxdeg = int(args[2]) if len(args) > 2 else 51
    t0 = time.time()
    A, b, s = load(path, perturb)
    print("tableau", path, "stages", s, "prec", ctx.prec, "perturb", perturb, flush=True)
    for name in systems:
        errs = run(A, b, s, name, maxdeg)
        first_bad = next((m + 1 for m, e in enumerate(errs) if not (e < arb("1e-60"))), None)
        upto = maxdeg - 1
        print("%s: max scaled error over h^1..h^%d: %s; h^%d: %s; first degree with error >= 1e-60: %s  (%.0fs)"
              % (name, upto, max(errs[:upto], key=lambda e: e.upper()).str(3), maxdeg, errs[-1].str(5),
                 first_bad, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
