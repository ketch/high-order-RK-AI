"""Replay the additional checks in the order-14 proof review.

Run python3 check.py with cc, pkg-config, FLINT 3 and SymPy available.
Only the temporary directory is written to. Use ordinary Python assertions.
"""
from collections import Counter
from ctypes import c_int
from fractions import Fraction
from math import factorial
from pathlib import Path
import json
import os
import shlex
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Enable Python assertions.")
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
INTERIOR = ROOT / "interior"
LOGS = ROOT.parents[1] / "realization/checks/o14_qi_Q19_b/logs/bases"


def height(m, i):
    """Lower convex hull ordinate at integer i."""
    return min([Fraction(m[i])] + [
        Fraction((k-i)*m[j] + (i-j)*m[k], k-j)
        for j in range(i) for k in range(i+1, len(m))])


def local_orders():
    charges, counts = Counter(), Counter()
    for log in sorted(LOGS.glob("*.log")):
        for line in log.read_text().splitlines():
            if "leaf: weight " not in line:
                continue
            def after(token):
                return line.split(token, 1)[1]
            def vector(token):
                return list(map(int, after(token).split("]")[0].split(",")))
            weight = int(after("leaf: weight ").split()[0])
            v = vector("w' [")
            m = vector("cofactor orders [")
            assert len(v) == 5 and min(v) == 0 and len(m) == 7
            bound = 2*sum(height(m, i) for i in range(1, 6)) - 10*v[0] - 5*v[4]
            reported = int(after("ord D_* ").split()[0])
            assert bound == reported, (log.name, bound, reported)
            if bound == 0:
                continue
            assert bound > 0
            if v[0] or v[4]:
                kind = "outer"
            elif min(m) > 0:
                kind = "rank"
            else:
                assert log.name == "v2_1.log" and "repeated scale only at c = 0" in line
                kind = "k=1"
            charges[kind] += int(bound)*weight
            counts[kind] += weight
    assert counts == dict(outer=100, rank=26, **{"k=1": 8})
    assert charges == dict(outer=2711, rank=600, **{"k=1": 16})
    assert sum(charges.values()) + 480 + 1728 == 45*123
    print("A1 local orders (recorded jets)", dict(charges), "sum", sum(charges.values()))


def compile_helpers(tmp):
    def flags(option):
        return shlex.split(subprocess.check_output(["pkg-config", option, "flint"], text=True))
    def build(name, source, shared=False, code=None):
        args = ["cc", "-O2", *flags("--cflags")]
        if shared:
            args += ["-shared", "-fPIC"]
        if code:
            args += ["-x", "c"]
        subprocess.run([*args, source, *flags("--libs"), "-o", tmp/name],
                       cwd=INTERIOR, input=code, text=True, check=True)
    build("project", "last_pair/project.c")
    build("poly.so", "poly.c", True)
    build("quotient.so", "../quotient.c", True)
    build("res.so", "-", True, """
#include "last_pair/residue.c"
poly *partdiff(poly *v, int i) {
    poly *w = newpoly();
    fmpq_mpoly_derivative(w, v, i, ctx);
    return w;
}
""")
    os.environ.update(INTERIOR_POLY=str(tmp/"poly.so"), LAST_RESIDUE=str(tmp/"res.so"),
                      QUOTIENT_LIB=str(tmp/"quotient.so"))


def triples(tmp):
    # Use the existing projection only to propose points. Check equations directly.
    sys.path.insert(0, str(INTERIOR/"last_pair"))
    import algebra_mod as ar
    from regular_fibre import necessity
    prime = 65537
    normal, projection = tmp/"normal", tmp/"projection"
    subprocess.run([sys.executable, "-B", INTERIOR/"last_pair/normal.py", normal], check=True)
    subprocess.run([tmp/"project", normal, str(prime), projection], check=True)
    ar.init(prime)
    h, d0, d1 = map(ar.read, projection.read_text().splitlines())
    layer = ar.E(ar.layer(h.p, 1))
    assert ar.deg(layer.p) == 1728
    data = json.loads((INTERIOR/"end_checks/remaining.json").read_text())["regular"]
    def parse(lines):
        return [ar.parse(s.encode()) for s in lines]
    curve, *co = parse(normal.read_text().splitlines())
    guards, shape = map(parse, (data["nonzero"], data["shape"]))
    diff = ar.signature("partdiff", ar.ptr, ar.ptr, c_int)
    def verify():
        x = ar.reduced(d1)/ar.reduced(d0)
        def ev(v):
            return ar.E(ar.evaluate(v, x.p))
        assert not ev(curve) and all(ev(g).inv() for g in guards)
        phi = list(map(ev, co))
        assert len(phi) == 7 and phi[0].inv() and phi[6].inv()
        phic = [i*phi[i] for i in range(1, 7)]
        common = ar.gcd(phi, phic)
        assert len(common) == 2
        c = -common[0]
        def at_scale(coeff):
            return sum(a*c**i for i, a in enumerate(coeff))
        assert c.inv() and not at_scale(phi) and not at_scale(phic)
        Ck, Cx = [ev(diff(curve, j)) for j in (0, 1)]
        Pk, Px = [at_scale(ev(diff(a, j)) for a in co) for j in (0, 1)]
        Pcc = at_scale(i*phic[i] for i in range(1, 6))
        assert Cx.inv() and ((Ck*Px-Cx*Pk)*Pcc).inv()
        f = [ev(v)*c**(4-j) for j, v in enumerate(shape)]
        assert f[0].inv() and f[-1].inv()
        moments = [sum(a*Fraction(factorial(i)*factorial(j), factorial(i+j+2))
                       for i, a in enumerate(f, 1)) for j in range(1, 8)]
        F, B = necessity(moments)
        assert len(F) == 8 and len(B) == 13
        assert ar.elt(F[-1]).inv() and ar.elt(B[-1]).inv() and len(ar.gcd(F, B)) == 1
        return True
    parts = ar.all_fibres(layer, verify)
    assert sum(n for n, ok in parts if ok) == 1728
    print("A1 triples mod 65537: all 1728 pass equations, unit Jacobian, guards and opposite gcd")


def degree_bounds():
    sys.path.insert(0, str(ROOT/"bb"))
    import ia_curve
    from backward import setup
    from algebra import prim
    def bd(row):
        return tuple(max(f.deg()[j] for f in row if f) for j in (0, 1))
    # a,b are the degrees of the base and fibre coordinate functions.
    for state, a, b, dh, du, accepted in [
            ("Ia", 18, 36, 439, 477, 1196),
            ("Ib", 54, 90, 2409, 2501, 3876),
            ("IIa", 54, 90, 2341, 2433, 3806)]:
        if state == "Ia":
            _, _, _, P, Q, _, _ = ia_curve.build()
            assert (bd(P), bd(Q)) == ((4, 3), (6, 4))
            f0, t0 = 2*a+2*b, b
        else:
            _, pars, n, P, Q, _ = setup(state)
            assert (bd(P), bd(Q)) == ((13, 6), (18, 9))
            assert bd(prim(n[1:])[0]) == (8, 3)
            assert bd(prim([pars[0], pars[-1]])[0]) == (5, 2)
            f0, t0 = 8*a+3*b, 5*a+2*b
        dc = bd(P)[0]*bd(Q)[1] + bd(P)[1]*bd(Q)[0]
        dtau = 3*(6*(f0+5*dc)+t0+dc)
        bound = dtau + a*max(du, dh+b) + b*(a-1)
        assert bound < a*accepted
        print(state, "scale, trace, residual bounds and quoted zero count:", dc, dtau, bound, a*accepted)


def newton_count():
    counts = {}
    for line in (ROOT/"bb/round10/checks.log").read_text().splitlines():
        if " tau " in line and " count " in line:
            n = int(line.split(" count ")[1].split()[0])
            if n > 0:
                key = tuple(line.split()[:2])
                assert key not in counts
                counts[key] = n
    assert sum(counts.values()) == 397
    assert 13829 + (419+48) + 64 + sum(counts.values()) == 3*4883+108 == 14757
    print("IIb positive Newton contributions (recorded jets):", sum(counts.values()))


if __name__ == "__main__":
    local_orders()
    newton_count()
    with tempfile.TemporaryDirectory(prefix="rk14_review_") as folder:
        tmp = Path(folder)
        compile_helpers(tmp)
        triples(tmp)
        degree_bounds()
