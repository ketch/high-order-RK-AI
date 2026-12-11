"""Checker A: build the eliminated system with lower7/gen_elim.py over Q (its GF(P) domain replaced by QQ),
check that its reduction mod P equals the msolve file term by term, and substitute a stored method.
Usage: python3 qq_subst.py FILE s p [lin] [d1] METHODFILE..."""
import sys, os
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
L7 = os.path.join(HERE, "..", "..", "effective_order", "lower7")
sys.path.insert(0, HERE)
sys.path.insert(1, L7)
from sympy.polys.domains import QQ
import gen_elim
from compare_ms import parse
from test_methods import load

mp.mp.dps = 200
gen_elim.GF = lambda P: QQ

if __name__ == "__main__":
    fn, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    opts = [o for o in sys.argv[4:] if o in ("lin", "d1")]
    meths = [o for o in sys.argv[4:] if o not in ("lin", "d1")]
    names, nmain, eqs, _, _ = gen_elim.build(s, p, d1="d1" in opts, lin="lin" in opts, verbose=False)
    fnames, P, polys = parse(fn)
    assert fnames == names, (fnames, names)
    assert len(polys) == len(eqs)
    for q, fq in zip(eqs, polys):
        d = {}
        for mon, cf in q.terms():
            m = tuple((k, e) for k, e in enumerate(mon[:len(names)]) if e)
            d[m] = int(cf.numerator) * pow(int(cf.denominator), -1, P) % P
        fd = {tuple(sorted(mon)): cf for cf, mon in fq}
        assert d == fd, "file differs from the QQ system mod P"
    print(f"{os.path.basename(fn)}: the QQ system ({len(eqs)} polynomials) reduces mod P to the file, term by term")
    for mf in meths:
        A, b, _ = load(mf)
        val = []
        for nm in names:
            if nm.startswith("c"):
                i = int(nm[1:]); val.append(sum(A[i - 1]))
            elif nm.startswith("b"):
                val.append(b[int(nm[1:]) - 1])
            else:
                i, j = map(int, nm[1:].split("_")); val.append(A[i - 1][j - 1])
        res = []
        for q in eqs:
            tot = mp.mpf(0)
            for mon, cf in q.terms():
                v = mp.mpf(int(cf.numerator)) / int(cf.denominator)
                for x, e in zip(val, mon):
                    if e:
                        v *= x ** e
                tot += v
            res.append(abs(tot))
        print(f"  at {os.path.basename(mf)}: max |value| over {len(res)} polynomials = {float(max(res)):.1e}")
