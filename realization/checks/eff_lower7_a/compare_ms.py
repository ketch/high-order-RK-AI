"""Checker A: evaluate the polynomials of an msolve input file of lower7/ at random points over GF(P) and compare
with the independent evaluator (indep_eval.py) at the same points.

For an eliminated file (elim_*.ms) each polynomial must equal the eliminated residual of a distinct tree
(non-pivot tree, orders 2..p; order 1 is used to eliminate b_1), and the d1 equations must equal
d_j = sum_i b_i a_ij + b_j c_j - b_j. For a file with beta kept (sys_*.ms), the point also sets the z variables to
the eliminated beta (mapping found by matching), so all pivot equations vanish and the others match.

Usage: python3 compare_ms.py FILE s p [d1] [lin] [npts]
"""
import sys, os, random, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indep_eval as IE
from indep_eval import ModP, eliminated_residuals, is_cat, trees, size


def parse(fn):
    txt = open(fn).read()
    assert "(" not in txt and ")" not in txt, "parenthesis in input"
    lines = txt.split("\n", 2)
    names = lines[0].strip().split(",")
    P = int(lines[1].strip())
    polys = []
    for ps in lines[2].split(","):
        ps = ps.strip()
        if not ps:
            continue
        terms = []
        for tm in ps.split("+"):
            coef = 1
            mon = []
            for fac in tm.split("*"):
                if re.fullmatch(r"\d+", fac):
                    coef = coef * int(fac)
                else:
                    if "^" in fac:
                        v, e = fac.split("^")
                        mon.append((names.index(v), int(e)))
                    else:
                        mon.append((names.index(fac), 1))
            assert 0 <= coef < P, "coefficient not reduced"
            terms.append((coef, mon))
        polys.append(terms)
    return names, P, polys


def evalp(terms, pt, P):
    s = 0
    for coef, mon in terms:
        v = coef
        for k, e in mon:
            v = v * pow(pt[k], e, P) % P
        s += v
    return s % P


if __name__ == "__main__":
    fn, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    opts = sys.argv[4:]
    d1, lin = "d1" in opts, "lin" in opts
    npts = int([o for o in opts if o.isdigit()][0]) if any(o.isdigit() for o in opts) else 2
    names, P, polys = parse(fn)
    ModP.P = P
    keep = is_cat if lin else (lambda t: True)
    elim = all(not nm.startswith("z") for nm in names)
    print(f"{os.path.basename(fn)}: {len(names)} unknowns, {len(polys)} polynomials, P = {P}, "
          f"beta {'eliminated' if elim else 'kept'}")
    rng = random.Random(12345)
    mapping = None
    for ptno in range(npts):
        val = {nm: rng.randrange(P) for nm in names if not nm.startswith("z")}
        A = [[ModP(0)] * s for _ in range(s)]
        for i in range(2, s + 1):
            for j in range(2, i):
                A[i - 1][j - 1] = ModP(val[f"a{i}_{j}"])
            A[i - 1][0] = ModP(val[f"c{i}"]) - sum((A[i - 1][j] for j in range(1, i - 1)), ModP(0))
        if "b1" in val:
            b = [ModP(val[f"b{i}"]) for i in range(1, s + 1)]
        else:
            b = [ModP(val[f"b{i}"]) for i in range(2, s + 1)]
            b = [ModP(1) - sum(b, ModP(0))] + b
        out, beta = eliminated_residuals(A, b, p, ModP(1), ModP(0), keep=keep, return_beta=True)
        mine = {}
        for n in out:
            for t, v in out[n].items():
                if n == 1 and "b1" not in val:
                    assert v == 0
                    continue
                mine[("tree", t)] = v.v
        if d1:
            c = [sum(A[i], ModP(0)) for i in range(s)]
            for j in range(s):
                mine[("d1", j + 1)] = (sum((b[i] * A[i][j] for i in range(s)), ModP(0)) + b[j] * c[j] - b[j]).v
        if not elim:
            # z variables: try the ordering of trees by repr within each order (as in ../trees.py)
            zt = [t for n in range(2, p) for t in sorted([t for t in trees(n) if keep(t)], key=repr)]
            assert len(zt) == sum(1 for nm in names if nm.startswith("z"))
            for k, t in enumerate(zt):
                val[f"z{k}"] = beta[t].v
        pt = [val[nm] for nm in names]
        vals = [evalp(q, pt, P) for q in polys]
        if not elim:
            zero = sum(1 for v in vals if v == 0)
            nonzero_mine = {k: v for k, v in mine.items() if v != 0}
            print(f"  point {ptno}: {zero} polynomials vanish (pivot rows / zero residuals)")
            vals = [v for v in vals if v != 0]
            mine = nonzero_mine
        if mapping is None:
            inv = {}
            for k, v in mine.items():
                inv.setdefault(v, []).append(k)
            assert all(len(x) == 1 for x in inv.values()), "value collision"
            mapping = []
            for v in vals:
                assert v in inv, "polynomial value not among the independent residuals"
                mapping.append(inv[v][0])
            assert len(set(mapping)) == len(mapping), "two polynomials match the same residual"
            unmatched = [k for k in mine if k not in set(mapping)]
            print(f"  point {ptno}: all {len(vals)} polynomials match distinct residuals; "
                  f"independent residuals not in the file: {len(unmatched)}")
            byorder = {}
            for k in mapping:
                key = size(k[1]) if k[0] == "tree" else "d1"
                byorder[key] = byorder.get(key, 0) + 1
            print("  polynomials per order:", byorder)
            for k in unmatched:
                print("   unmatched:", k, mine[k])
        else:
            ok = all(mine[k] == v for k, v in zip(mapping, vals))
            print(f"  point {ptno}: same tree mapping reproduces all values: {ok}")
            assert ok
