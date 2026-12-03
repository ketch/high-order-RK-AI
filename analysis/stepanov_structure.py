"""Structure of explicit RK tableaux in the terms of Stepanov, ETNA 63 (2025) 609-626.

Computed for each method (high-precision floats, mpmath):
  - nodes c = A 1, weights b, zero pattern of A;
  - per stage: stage order (Def. 4.2: Q_i(t) = 0 for all |t| <= p), strong stage order (Def. 4.1),
    C(eta) (bushy-tree stage order), weak stage co-order (D_j = 0 for all d in D_p, Def. 4.9 applied
    to a one-stage cluster), D(zeta) per column;
  - node clusters (stages with equal nodes): quadrature or not, cluster order p (largest p with
    span{Q(t)|_S : |t| <= p} orthogonal to b|_S), cluster co-order p* (largest p* with
    D_{p*}|_S orthogonal to 1|_S and to that Q-span), and the dimensions (d, d*);
  - weights per distinct node, and the degree of exactness of the resulting quadrature rule.

Notation (Stepanov, Sec. 2): Q(t) = A Phi(t) - c^{|t|}/t!,  D(t) = (b.Phi(t)^T) A - b.(1 - c^{|t|})^T / t!.
D_0 = {0}, D_1 = span(d_0), D_p = span(D_{p-1}.1, D_{p-1}.c^T, D_{p-1} A, D(t) for |t| = p).

Usage: python3 stepanov_structure.py {stepanov|khashin|moenius} [pmax]
"""
import json
import os
import sys
from functools import lru_cache

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
mp.mp.dps = 60
TOL = mp.mpf(10) ** -25          # zero threshold (data accurate to >= 40 digits, see loaders)


# ------------------------------------------------------------------ trees
@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return [()]
    out = set()

    def gen(remaining, maxsize, acc):
        if remaining == 0:
            out.add(tuple(sorted(acc)))
            return
        for m in range(min(remaining, maxsize), 0, -1):
            for t in trees(m):
                gen(remaining - m, m, acc + [t])
    gen(n - 1, n - 1, [])
    return sorted(out)


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(u) for u in t)


@lru_cache(maxsize=None)
def tfact(t):
    g = order(t)
    for u in t:
        g *= tfact(u)
    return g


# ------------------------------------------------------------------ loaders
def load_stepanov():
    sys.path.insert(0, ROOT)
    cwd = os.getcwd()
    os.chdir(ROOT)
    import verify_stepanov15 as V
    _, _, _, cn, bn, An = V.load("data/stepanov15_order10.txt")
    os.chdir(cwd)
    return [list(r) for r in An], list(bn), 10


def load_khashin():
    s = 13
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    for line in open(os.path.join(ROOT, "data", "khashin13_order9_refined_S1.txt")):
        f = line.split()
        if not f or f[0] == "#":
            continue
        if f[0] == "a":
            A[int(f[1]) - 1][int(f[2]) - 1] = mp.mpf(f[3])
        elif f[0] == "b":
            b[int(f[1]) - 1] = mp.mpf(f[2])
    return A, b, 9


def load_moenius():
    """Evaluate the exact tower data at the paper's embedding (t0 ~ 0.87696, y0 ~ 0.42084)."""
    d = json.load(open(os.path.join(ROOT, "data", "moenius13_order9_tower.json")))
    tw, sysd = d["tower"], d["system"]
    F = [mp.mpf(int(x)) for x in tw["F"]]

    def q(x):
        n, _, dd = x.partition("/")
        return mp.mpf(int(n)) / (int(dd) if dd else 1)

    P0 = [q(x) for x in tw["P0"]]
    P1 = [q(x) for x in tw["P1"]]
    pev = lambda P, x: mp.polyval(list(reversed(P)), x)
    Fn = [x / F[8] for x in F]   # monic, to keep the solver's tolerance meaningful
    # bracket from the paper's isolating interval (0.876709, 0.878906]; sign change checked here
    lo, hi = mp.mpf("0.876709"), mp.mpf("0.878906")
    assert pev(Fn, lo) * pev(Fn, hi) < 0
    t0 = mp.findroot(lambda x: pev(Fn, x), (lo, hi), solver="illinois")
    assert abs(pev(Fn, t0)) < mp.mpf(10) ** -50
    p0, p1 = pev(P0, t0), pev(P1, t0)
    roots = [(p1 + sg * mp.sqrt(p1**2 + 4 * p0)) / 2 for sg in (1, -1)]
    y0 = min(roots, key=lambda y: abs(y - mp.mpf("0.420844326389")))
    assert abs(y0 - mp.mpf("0.420844326389")) < 1e-11 and abs(t0 - mp.mpf("0.876959382655")) < 1e-11

    s = 13
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    vals = {k: q(v) for k, v in sysd["fixed"].items()}
    for k in sysd["free"]:
        u, v = tw["uv"][k]
        vals[k] = sum(q(x) * t0**i for i, x in enumerate(u)) + y0 * sum(q(x) * t0**i for i, x in enumerate(v))
    for k, v in vals.items():
        if k[0] == "a":
            i, j = map(int, k[1:].split(","))
            A[i - 1][j - 1] = v
        else:
            b[int(k[1:]) - 1] = v
    return A, b, 9


# ------------------------------------------------------------------ linear algebra helpers
def iszero(x):
    return abs(x) < TOL


def orth_basis(vectors):
    """Orthonormal basis (Gram-Schmidt, twice) of the span of the given vectors."""
    basis = []
    for v in vectors:
        w = list(v)
        for _ in range(2):
            for e in basis:
                pr = mp.fsum(a * b for a, b in zip(w, e))
                w = [a - pr * b for a, b in zip(w, e)]
        nrm = mp.sqrt(mp.fsum(a * a for a in w))
        scale = max([abs(a) for a in v] + [mp.mpf(1)])
        if nrm > TOL * scale:
            basis.append([a / nrm for a in w])
    return basis


def dot(x, y):
    return mp.fsum(a * b for a, b in zip(x, y))


# ------------------------------------------------------------------ analysis
def analyze(A, b, p, pmax):
    s = len(b)
    c = [mp.fsum(A[i][:i]) for i in range(s)]
    one = [mp.mpf(1)] * s
    for i in range(s):
        for j in range(i, s):
            assert A[i][j] == 0

    def matvec(v):
        return [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(s)]

    def vecmat(d):
        return [mp.fsum(d[i] * A[i][j] for i in range(j + 1, s)) for j in range(s)]

    phi = {}

    def Phi(t):
        if t not in phi:
            v = list(one)
            for u in t:
                w = matvec(Phi(u))
                v = [x * y for x, y in zip(v, w)]
            phi[t] = v
        return phi[t]

    def Q(t):
        w = matvec(Phi(t))
        n, f = order(t), tfact(t)
        return [w[i] - c[i] ** n / f for i in range(s)]

    def Dt(t):
        n, f = order(t), tfact(t)
        row = [b[i] * Phi(t)[i] for i in range(s)]
        r = vecmat(row)
        return [r[j] - b[j] * (1 - c[j] ** n) / f for j in range(s)]

    # order check
    maxres = max(abs(dot(b, Phi(t)) - mp.mpf(1) / tfact(t)) for n in range(1, p + 1) for t in trees(n))
    print(f"s = {s}, claimed order {p}: max |b Phi(t) - 1/t!| over |t| <= {p}: {mp.nstr(maxres, 3)}")
    nxt = max(abs(dot(b, Phi(t)) - mp.mpf(1) / tfact(t)) for t in trees(p + 1))
    print(f"   order {p + 1} conditions: max residual {mp.nstr(nxt, 3)}")

    # ---- per-stage stage order (Def 4.2), C(eta), strong stage order (Def 4.1)
    Qs = {n: [Q(t) for t in trees(n)] for n in range(1, pmax + 1)}
    stage_order = []
    for i in range(s):
        q = 0
        for n in range(1, pmax + 1):
            if all(iszero(v[i]) for v in Qs[n]):
                q = n
            else:
                break
        stage_order.append(q if q < pmax else f">={pmax}")
    bushy = lambda n: tuple([()] * (n - 1))        # [bullet^{n-1}], |t| = n
    C_eta = []
    for i in range(s):
        e = 0
        for n in range(1, pmax + 1):
            if iszero(Q(bushy(n))[i]):
                e = n
            else:
                break
        C_eta.append(e if e < pmax else f">={pmax}")
    strong = [None] * s
    for i in range(s):
        best = 0
        for n in range(1, pmax + 1):
            ok = all(iszero(Q(bushy(k))[i]) for k in range(1, n + 1))
            ok = ok and all(strong[j] is not None and (strong[j] == "inf" or strong[j] >= n - 1)
                            for j in range(i) if not iszero(A[i][j]))
            if ok:
                best = n
            else:
                break
        strong[i] = "inf" if (i == 0) else best
    # ---- D-type spaces D_p
    Dsp = {0: []}
    gens = [Dt(())]
    Dsp[1] = orth_basis(gens)
    for n in range(2, pmax + 1):
        g = []
        for d in Dsp[n - 1]:
            g.append(d)
            g.append([x * y for x, y in zip(d, c)])
            g.append(vecmat(d))
        g += [Dt(t) for t in trees(n)]
        Dsp[n] = orth_basis(g)
    coorder = []
    for j in range(s):
        q = 0
        for n in range(1, pmax + 1):
            if all(iszero(d[j]) for d in Dsp[n]):
                q = n
            else:
                break
        coorder.append(q if q < pmax else f">={pmax}")
    D_zeta = []
    for j in range(s):
        z = 0
        for n in range(1, pmax + 1):
            dn = vecmat([b[i] * c[i] ** (n - 1) for i in range(s)])
            if iszero(dn[j] - b[j] * (1 - c[j] ** n) / n):
                z = n
            else:
                break
        D_zeta.append(z if z < pmax else f">={pmax}")

    # ---- print stage table
    print("\nstage   c                      b                      stage-ord strong C(eta) co-ord D(zeta)")
    for i in range(s):
        print(f"{i + 1:4d}  {mp.nstr(c[i], 15):>22s} {mp.nstr(b[i], 15):>22s}  {str(stage_order[i]):>8s} "
              f"{str(strong[i]):>6s} {str(C_eta[i]):>6s} {str(coorder[i]):>6s} {str(D_zeta[i]):>6s}")

    # ---- zero pattern
    print("\nzero pattern of A (. = 0, x = nonzero), b in last row:")
    for i in range(s):
        print("   " + "".join("." if iszero(A[i][j]) else "x" for j in range(i)))
    print("b: " + "".join("." if iszero(x) else "x" for x in b))

    # ---- node clusters
    groups = []
    for i in range(s):
        for g in groups:
            if abs(c[g[0]] - c[i]) < TOL:
                g.append(i)
                break
        else:
            groups.append([i])
    print("\nnode clusters (stages with equal nodes):")
    print("   stages        c                 sum b             type   order/co-order (d, d*), Pareto pairs")
    for g in groups:
        bS = [b[i] for i in g]
        quad = not iszero(mp.fsum(bS))
        # For each candidate cluster order po (span{Q(t)|S, |t|<=po} orthogonal to b|S), the largest
        # co-order pc with D_pc|S orthogonal to 1|S and to that Q-span. Report the Pareto pairs.
        Qspan = {0: []}
        for n in range(1, pmax + 1):
            Qspan[n] = orth_basis([[v[i] for i in g] for m in range(1, n + 1) for v in Qs[m]])
        DSn = {n: orth_basis([[d[i] for i in g] for d in Dsp[n]]) for n in range(1, pmax + 1)}
        pairs = []
        for po in range(0, pmax + 1):
            Qp = Qspan[po]
            if not all(iszero(dot(qv, bS)) for qv in Qp):
                break
            if not quad and len(Qp) >= len(g):
                break
            pc, dstar = 0, 0
            for n in range(1, pmax + 1):
                DS = DSn[n]
                if all(iszero(mp.fsum(dv)) for dv in DS) and all(iszero(dot(dv, qv)) for dv in DS for qv in Qp):
                    pc, dstar = n, len(DS)
                else:
                    break
            dq = (len(g) - 1 - dstar) if quad else (len(g) - dstar)
            pairs.append((po, pc, dq, dstar))
        front = [x for x in pairs if not any(y[0] >= x[0] and y[1] >= x[1] and y != x for y in pairs)]
        fmt = lambda v: str(v) if v < pmax else f">={pmax}"
        txt = "  ".join(f"{fmt(po)}/{fmt(pc)} ({dq},{ds})" for po, pc, dq, ds in front)
        print(f"   {str([i + 1 for i in g]):12s} {mp.nstr(c[g[0]], 12):>16s} {mp.nstr(mp.fsum(bS), 12):>18s}"
              f"   {'quad' if quad else 'non-q':5s}  {txt}")

    # ---- quadrature on distinct weighted nodes
    nodes = [(c[g[0]], mp.fsum(b[i] for i in g)) for g in groups if not iszero(mp.fsum(b[i] for i in g))]
    deg = -1
    for k in range(0, 3 * s):
        if iszero(mp.fsum(w * x**k for x, w in nodes) - mp.mpf(1) / (k + 1)):
            deg = k
        else:
            break
    print(f"\nquadrature: {len(nodes)} distinct weighted nodes, degree of exactness {deg}")
    print("   nodes:  " + ", ".join(mp.nstr(x, 10) for x, _ in sorted(nodes)))
    print("   weights:" + ", ".join(mp.nstr(w, 10) for _, w in sorted(nodes)))
    print(f"   D(1) (d_0 = 0): {all(iszero(x) for x in Dt(()))};  c_s = 1: {iszero(c[-1] - 1)}")
    print(f"   zero weights at stages: {[i + 1 for i in range(s) if iszero(b[i])]}")


def load_zhang(tag):
    """Zhang's 16-stage order-10 method, Appendix A.1 or A.2 of arXiv:1911.00318 (~67 digits)."""
    s = 16
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    for line in open(os.path.join(ROOT, "data", f"zhang16_order10_{tag}.txt")):
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        if f[0] == "a":
            A[int(f[1]) - 1][int(f[2]) - 1] = mp.mpf(f[3])
        elif f[0] == "b":
            b[int(f[1]) - 1] = mp.mpf(f[2])
    return A, b, 10


def main():
    which = sys.argv[1]
    pmax = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    loaders = {"stepanov": load_stepanov, "khashin": load_khashin, "moenius": load_moenius,
               "zhangA1": lambda: load_zhang("A1"), "zhangA2": lambda: load_zhang("A2")}
    A, b, p = loaders[which]()
    print(f"===== {which} =====")
    analyze(A, b, p, pmax)


if __name__ == "__main__":
    main()
