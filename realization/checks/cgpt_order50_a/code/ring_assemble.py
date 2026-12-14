"""Theorem E assembly of the 266-stage tableau from build.py's exact checkpoint, carried out in a
ring that receives the exact data by a ring homomorphism: F_p (reduction modulo a prime p) or arb
balls (rigorous enclosures).  The same formulas as assemble.py (see its docstring).

Usage:
  python3 ring_assemble.py CHECKPOINT modp P OUT_TXT        -> tableau reduced mod P ('a i j r', 0 <= r < P),
                                                               bush values mod P
  python3 ring_assemble.py CHECKPOINT arb PREC DECIMAL_FILE  -> enclosures of the exact tableau, compared
                                                               with the decimal file; bush values

Modulo P: every denominator of the checkpoint data, every z_sp numerator and the Vandermonde
determinant of the marks are checked to be P-units, so the reduction of the exact rational tableau
equals the tableau computed in F_P (Z_(P) -> F_P is a ring homomorphism; the only divisions are by
these units).
"""
import pickle
import sys
import time
from math import factorial

from flint import fmpq, arb, ctx

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


class Fp:
    def __init__(self, p):
        self.p = p

    def conv(self, s):
        q = fmpq(s) if not isinstance(s, fmpq) else s
        d = int(q.denominator) % self.p
        assert d != 0, "denominator divisible by P"
        return int(q.numerator) % self.p * pow(d, -1, self.p) % self.p

    def inv(self, x):
        assert x % self.p != 0, "division by a multiple of P"
        return pow(x, -1, self.p)

    def add(self, a, b): return (a + b) % self.p
    def mul(self, a, b): return a * b % self.p
    def zero(self): return 0
    def one(self): return 1
    def is_zero(self, a): return a % self.p == 0


class Arb:
    def conv(self, s):
        q = fmpq(s) if not isinstance(s, fmpq) else s
        return arb(q)                       # correctly rounded enclosure at ctx.prec

    def inv(self, x):
        assert not x.contains(0)
        return 1 / x

    def add(self, a, b): return a + b
    def mul(self, a, b): return a * b
    def zero(self): return arb(0)
    def one(self): return arb(1)
    def is_zero(self, a): return a.is_zero()


def to_unit_diagonal(ck, hat):
    """Change of normalization of the linear correction: signed rows with R_i[i] = 1 and zt = z
    (At_hat = Z At Z^-1, rows R = r Z^-1), as in the claimed construction.  z_sp of Theorem E becomes
    rho_hat/pi = (old z_sp)/z_j where rho_j != 0, and stays 1 where rho_j = 0."""
    z0 = [fmpq(t) for t in hat["z"]]
    rho = [fmpq(t) for t in hat["rho"]]
    n2 = ck["n2"]
    At = [[fmpq(t) for t in r] for r in ck["At"]]
    ck = dict(ck)
    ck["At"] = [[z0[i] * At[i][l] / z0[l] for l in range(i)] for i in range(n2)]
    ck["Hc"] = [[fmpq(t) / z0[l] for l, t in enumerate(r)] for r in ck["Hc"]]
    zc = [fmpq(t) for t in ck["zc"]]
    ck["zc"] = [str(zc[sp] / z0[n2 - 1 - sp]) if rho[n2 - 1 - sp] != 0 else "1" for sp in range(n2)]
    ck["zt"] = [str(t) for t in z0]
    return ck


def assemble(ck, R):
    C = R.conv
    neg = (lambda x: -x) if isinstance(R, Arb) else (lambda x: (-x) % R.p)
    n1, n2, E = ck["n1"], ck["n2"], ck["E"]
    N = n1 + n2
    A = [[C(t) for t in r] for r in ck["A"]]
    Yb = [[C(t) for t in r] for r in ck["Yb"]]
    Fb = [[C(t) for t in r] for r in ck["Fb"]]
    pool = [fmpq(t) for t in ck["pool"]]
    X = [fmpq(t) for t in ck["X"]]
    zq = [fmpq(t) for t in ck["zc"]]
    if isinstance(R, Fp):
        assert all(int(t.numerator) % R.p for t in zq), "some z numerator divisible by P"
    zc = [C(t) for t in zq]
    Hc = [[C(t) for t in r] for r in ck["Hc"]]
    At = [[C(t) for t in r] for r in ck["At"]]
    D = fmpq(ck["D"])
    nY, nF = 25, 20
    log("data converted")
    # Lagrange basis on the marks, exactly over Q (small), then mapped
    from flint import fmpq_mat
    Linv_q = fmpq_mat([[x ** i for i in range(nF)] for x in pool]).inv()
    Linv = [[Linv_q[i, m] for m in range(nF)] for i in range(nF)]
    Wint = (fmpq_mat([[fmpq(factorial(k) * factorial(j), factorial(k + j + 2)) for j in range(nF)]
                      for k in range(E + 1)]) * Linv_q).tolist()
    Lint = (fmpq_mat([[fmpq(1, j + 1) for j in range(nF)]]) * Linv_q).tolist()[0]
    jr = lambda sp: n2 - 1 - sp

    def dot(u, v):
        s = R.zero()
        for a, b in zip(u, v):
            s = R.add(s, R.mul(a, b))
        return s

    # exact (rational, small) parts of the coefficient vectors, mapped into R
    Q_small = []
    for sp in range(n2):
        x = X[sp]
        q = [fmpq(0)] * (nY + nF)
        for i in range(24):
            q[i + 1] += (i + 1) * x ** i
        for m in range(nF):
            q[nY + m] += sum((x ** i * Linv[i][m] for i in range(nF)), fmpq(0))
        Q_small.append([C(t) for t in q])
    cG = [[neg(R.mul(zc[sp], t)) for t in Q_small[sp]] for sp in range(n2)]
    Hd = [[R.mul(Hc[k][jr(sp)], C(1 / D ** k)) for k in range(E + 1)] for sp in range(n2)]
    WintR = [[C(t) for t in r] for r in Wint]
    Dr = C(D)
    cU, corrU = [], []
    for sp in range(n2):
        j = jr(sp)
        w = [R.zero()] * nY + [dot(Hd[sp], [WintR[k][m] for k in range(E + 1)]) for m in range(nF)]
        corr = []
        izs = R.inv(zc[sp])
        for up in range(sp):
            a2 = R.mul(Dr, At[jr(up)][j])
            for t in range(nY + nF):
                w[t] = R.add(w[t], R.mul(a2, cG[up][t]))
            corr.append(R.mul(R.mul(a2, zc[up]), izs))
        u = [R.mul(t, izs) for t in w]
        for i in range(nY):
            u[i] = R.add(u[i], C(X[sp] ** i))
        cU.append(u)
        corrU.append(corr)
    zt = [fmpq(t) for t in ck["zt"]] if "zt" in ck else [fmpq(1)] * n2
    b2 = [C(zt[jr(sp)]) for sp in range(n2)]               # b2 = zt reversed
    cB = [R.one()] * nY + [C(t) for t in Lint]
    for sp in range(n2):
        for t in range(nY + nF):
            cB[t] = R.add(cB[t], R.mul(b2[sp], cG[sp][t]))
    log("coefficients done")
    basis = Yb + Fb
    cols = list(zip(*basis))
    for sp in range(n2):
        A.append([dot(cU[sp], col) for col in cols] + corrU[sp])
    b = [dot(cB, col) for col in cols] + [R.mul(bt, z) for bt, z in zip(b2, zc)]
    log("assembled")
    nodes = [C(t) for t in ck["nodes"]]
    assert len(A) == N and all(len(A[i]) == i for i in range(N))
    return A, b, nodes


def main():
    args = sys.argv[1:]
    hat = None
    if "--hat" in args:
        k = args.index("--hat")
        hat = pickle.load(open(args[k + 1], "rb"))
        del args[k:k + 2]
    sys.argv[1:] = args
    ck = pickle.load(open(sys.argv[1], "rb"))
    log("checkpoint loaded")
    if hat is not None:
        ck = to_unit_diagonal(ck, hat)
        log("correction converted to the unit-diagonal normalization")
    mode = sys.argv[2]
    if mode == "modp":
        P = int(sys.argv[3])
        R = Fp(P)
        A, b, nodes = assemble(ck, R)
        c = [sum(r) % P for r in A]
        print("row sums equal the nodes mod P:", c == nodes)
        bush = [((k + 1) * sum(bi * pow(ci, k, P) for bi, ci in zip(b, c)) - 1) % P for k in range(52)]
        print("bush (k+1) b.c^k - 1 mod P, k = 0..49 all zero:", all(t == 0 for t in bush[:50]),
              "; k = 50:", bush[50], "; k = 51:", bush[51])
        with open(sys.argv[4], "w") as fh:
            fh.write("# 266-stage tableau of check A (cgpt/order50), exact rational tableau REDUCED MODULO %d.\n" % P)
            fh.write("# Only meaningful with spancheck.py ... %d (entries are residues).\n" % P)
            for i in range(len(A)):
                for j in range(i):
                    if A[i][j]:
                        fh.write("a %d %d %d\n" % (i + 1, j + 1, A[i][j]))
            for i in range(len(b)):
                if b[i]:
                    fh.write("b %d %d\n" % (i + 1, b[i]))
        log("written", sys.argv[4])
    elif mode == "arb":
        ctx.prec = int(sys.argv[3])
        R = Arb()
        A, b, nodes = assemble(ck, R)
        s = len(A)
        ok = all((sum(A[i], arb(0)) - nodes[i]).contains(0) for i in range(s))
        print("row sums enclose the nodes:", ok)
        c = nodes
        for k in range(51):
            d = (k + 1) * sum((bi * ci ** k for bi, ci in zip(b, c)), arb(0)) - 1
            if k < 50:
                assert d.contains(0), k
        print("bush k = 0..49: all enclosures contain 0; 51 b.c^50 - 1 =", d.str(20))
        maxA = max(abs(t).upper() for r in A for t in r)
        maxb = max(abs(t).upper() for t in b)
        print("max |a| <=", maxA.str(8), " max |b| <=", maxb.str(8))
        # compare with the decimal file
        tol = arb("1e-400")
        worst = arb(0)
        worst_rad = arb(0)
        n = 0
        seen = set()
        for line in open(sys.argv[4]):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            if p[0] == "a":
                i, j = int(p[1]), int(p[2]); x = A[i - 1][j - 1]; v = p[3]
            else:
                i, j = int(p[1]), None; x = b[i - 1]; v = p[2]
            assert (p[0], i, j) not in seen
            seen.add((p[0], i, j))
            dval = arb(v)                    # enclosure of the decimal (exact if representable)
            err = abs(x - dval) / max(arb(1), abs(dval))
            assert err < tol, (p[0], i, j, err.str(5))
            if err.upper() > worst.upper():
                worst = err
            rad = arb(x.rad())
            if rad > worst_rad:
                worst_rad = rad
            n += 1
        assert n == s * (s - 1) // 2 + s == len(seen)
        print("compared", n, "decimal coefficients: every |exact - decimal| / max(1,|decimal|) < 1e-400;",
              "largest bound", worst.upper().str(5), "; largest enclosure radius", worst_rad.str(5))
    log("done")


if __name__ == "__main__":
    main()
