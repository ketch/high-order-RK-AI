# checker A: compare the Julia parser's exact values with sympy's
import sys, sympy as S
for f in ["calib/kindA2_Ia", "calib/kindA2_IIa", "calib/kindB_br1", "calib/kindB_br2"]:
    lines = [l for l in open(f + ".sys") if l.strip() and not l.strip().startswith('#')]
    vn = lines[0].split(':', 1)[1].split(); xs = S.symbols(vn)
    P = {}
    for l in lines[1:]:
        nm, ex = l.split(':', 1); P[nm.strip()] = S.sympify(ex.strip().replace('^', '**'), locals={v: x for v, x in zip(vn, xs)})
    bad = 0; n = 0
    for l in open(f + ".jlvals"):
        nm, pt, v = l.split()
        pt = [int(t) for t in pt.split(',')]
        sv = P[nm].subs(dict(zip(xs, pt)))
        n += 1
        if int(sv) != int(v): bad += 1; print("MISMATCH", f, nm, pt, sv, v)
    print(f, ": compared", n, "values, mismatches", bad)
