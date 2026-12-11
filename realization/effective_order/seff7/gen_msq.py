"""msolve input for the g-form system of qsys.py (optionally restricted to a family of famcount.py).
Usage: python3 gen_msq.py s p [d1] [stab] [lin] [newton] [fam=name] [fix=var:value] [rab=expr] [P=prime | P=0] > file.ms
P=0: characteristic 0, each polynomial scaled to integer coefficients (content removed).
P=prime: coefficients reduced modulo P (P < 2^31). No parentheses are written (asserted)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsys import build
from famcount import fams
from math import lcm, gcd
from functools import reduce

def poly_line(q, names, P):
    terms = list(q.terms())
    den = reduce(lcm, [int(c.denominator) for _, c in terms], 1)
    ints = [int(c.numerator) * (den // int(c.denominator)) for _, c in terms]
    g = reduce(gcd, [abs(v) for v in ints], 0) or 1
    ints = [v // g for v in ints]
    out = []
    for (mon, _), cf in zip(terms, ints):
        if P:
            cf %= P
            if cf == 0:
                continue
        fac = []
        for nm, ex in zip(names, mon):
            if ex == 1: fac.append(nm)
            elif ex > 1: fac.append(f"{nm}^{ex}")
        if not fac:
            out.append(str(cf))
        elif cf == 1:
            out.append("*".join(fac))
        elif cf == -1:
            out.append("-" + "*".join(fac))
        else:
            out.append(str(cf) + "*" + "*".join(fac))
    s = "+".join(out).replace("+-", "-")
    assert "(" not in s and ")" not in s and s
    return s

if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2]); opts = sys.argv[3:]
    P = 0; fam = None
    for o in opts:
        if o.startswith("P="): P = int(o[2:])
        if o.startswith("fam="): fam = fams[o[4:]]
    assert P == 0 or P < 2**31
    fix = {}
    for o in opts:
        if o.startswith("fix="):          # fix=c2:3/7  (variable fixed to a rational value)
            nm, v = o[4:].split(":"); fix[nm] = v
    rab = [o[4:] for o in opts if o.startswith("rab=")]   # rab=c2  (nonzero factors, w * prod - 1)
    names, eqs, R, labels, _ = build(s, p, d1="d1" in opts, stab="stab" in opts, lin="lin" in opts, fam=fam,
                                     newton="newton" in opts, rab=rab or None)
    if fix:
        from sympy import Rational
        gens = dict(zip(names, R.gens))
        idx = [names.index(nm) for nm in fix]
        eqs = [q.evaluate([(gens[nm], Rational(v)) for nm, v in fix.items()]) if False else q for q in eqs]
        newnames = [nm for nm in names if nm not in fix]
        from sympy.polys.rings import ring
        from sympy.polys.domains import QQ
        R2, *g2 = ring(",".join(newnames), QQ)
        sub = []
        for q in eqs:
            acc = R2(0)
            for mon, cf in q.terms():
                t = R2(cf)
                for nm, e in zip(names, mon):
                    if e == 0: continue
                    t = t * ((R2(Rational(fix[nm])) if nm in fix else g2[newnames.index(nm)]) ** e)
                acc += t
            if acc != 0:
                sub.append(acc)
        names, eqs = newnames, sub
    nsl = [int(o[6:]) for o in opts if o.startswith("slice=")]
    if nsl:
        # random affine-linear slices in the tableau unknowns (c, a, b), for positive controls only
        import random
        rng = random.Random(12345)
        from sympy.polys.rings import ring
        from sympy.polys.domains import QQ
        R3, *g3 = ring(",".join(names), QQ)
        conv = []
        for q in eqs:
            acc = R3(0)
            for mon, cf in q.terms():
                t = R3(cf)
                for gg, e in zip(g3, mon):
                    if e: t = t * gg ** e
                acc += t
            conv.append(acc)
        tab = [g3[i] for i, nm in enumerate(names) if nm[0] in "cab"]
        for _ in range(nsl[0]):
            conv.append(R3(rng.randrange(1, 1000)) + sum((R3(rng.randrange(-1000, 1000)) * x for x in tab), R3(0)))
        eqs = conv
    print(",".join(names)); print(P)
    print(",\n".join(poly_line(q, names, P) for q in eqs))
    sys.stderr.write(f"{len(names)} variables, {len(eqs)} equations, max terms {max(len(q.terms()) for q in eqs)}\n")
