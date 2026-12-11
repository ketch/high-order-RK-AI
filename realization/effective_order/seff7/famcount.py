"""Number of effective-order conditions (after eliminating beta) visible on a cut-closed family of trees.
count_n = |T_n| - rank of L_n restricted to rows T_n, columns T_(n-1); L_n(t, u) = #leaves of t whose removal
gives u, minus 1 if t = [u] (NOTES.md Section 1). Exact rational rank via sympy."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from trees import trees_of_order, order, keep_root_cuts, coproduct
from sympy import Matrix

def remove_leaf_results(t):
    out = {}
    def rec(t):
        res = []
        for i, ch in enumerate(t):
            rest = t[:i] + t[i+1:]
            if ch == ():
                res.append(tuple(sorted(rest)))
            else:
                for ch2 in rec(ch):
                    res.append(tuple(sorted(rest + (ch2,))))
        return res
    for u in rec(t):
        out[u] = out.get(u, 0) + 1
    return out

def Lrow(t):
    d = remove_leaf_results(t)
    if len(t) == 1:
        d[t[0]] = d.get(t[0], 0) - 1
    return d

def is_chain(t):
    return t == () or (len(t) == 1 and is_chain(t[0]))
def height(t):
    return 0 if t == () else 1 + max(height(c) for c in t)
def branch_depth(t, d=0):
    """depth of the first vertex with >= 2 children (None if chain)"""
    if len(t) >= 2: return d
    if len(t) == 0: return None
    return branch_depth(t[0], d + 1)

def count(fam, p):
    per = []
    for n in range(1, p + 1):
        rows = [t for t in trees_of_order(n) if fam(t)]
        if n <= 2:
            per.append(len(rows)); continue
        cols = [u for u in trees_of_order(n - 1) if fam(u)]
        M = Matrix([[Lrow(t).get(u, 0) for u in cols] for t in rows])
        per.append(len(rows) - M.rank())
    return per

def closed(fam, p):
    for n in range(1, p + 1):
        for t in trees_of_order(n):
            if not fam(t): continue
            for (f, tr), m in coproduct(t).items():
                for u in f:
                    if not fam(u): return False, t, u
                if tr is not None and not fam(tr): return False, t, tr
    return True, None, None

fams = {
 'all': lambda t: True,
 'rootchains': lambda t: all(is_chain(c) for c in t) or is_chain(t),
 'height<=2': lambda t: height(t) <= 2,
 'height<=3': lambda t: height(t) <= 3,
 'root+childbranch_then_chains': lambda t: is_chain(t) or all(all(is_chain(g) for g in c) for c in t),
}
if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    for name, f in fams.items():
        ok = closed(f, p)
        per = count(f, p)
        print(name, "cut-closed" if ok[0] else f"NOT closed {ok[1:]}", per, sum(per),
              "trees", [sum(1 for t in trees_of_order(n) if f(t)) for n in range(1, p + 1)])

def leaves(t):
    return 1 if t == () else sum(leaves(c) for c in t)
def maxdeg(t):
    return len(t) if t == () else max([len(t)] + [maxdeg(c) for c in t])
def nbranch(t):
    return (1 if len(t) >= 2 else 0) + sum(nbranch(c) for c in t)
fams.update({
 'leaves<=2': lambda t: leaves(t) <= 2,
 'leaves<=3': lambda t: leaves(t) <= 3,
 'leaves<=4': lambda t: leaves(t) <= 4,
 'maxdeg<=2': lambda t: maxdeg(t) <= 2,
 'nbranch<=1': lambda t: nbranch(t) <= 1,
 'nbranch<=2': lambda t: nbranch(t) <= 2,
 'h3_and_F3': lambda t: height(t) <= 3 and (is_chain(t) or all(all(is_chain(g) for g in c) for c in t)),
 'maxdeg<=2_h3': lambda t: maxdeg(t) <= 2 and height(t) <= 3,
 'leaves<=3_F3': lambda t: leaves(t) <= 3 and (is_chain(t) or all(all(is_chain(g) for g in c) for c in t)),
})
fams.update({
 'L3_NB1': lambda t: leaves(t) <= 3 and nbranch(t) <= 1,
 'L3_MD2': lambda t: leaves(t) <= 3 and maxdeg(t) <= 2,
 'L3_h4': lambda t: leaves(t) <= 3 and height(t) <= 4,
 'L3_h5': lambda t: leaves(t) <= 3 and height(t) <= 5,
 'L2_or_rootchains': lambda t: leaves(t) <= 2 or is_chain(t) or all(is_chain(c) for c in t),
})
fams.update({
 'L3_h4c': lambda t: leaves(t) <= 3 and (height(t) <= 4 or is_chain(t)),
 'L3_h3c': lambda t: leaves(t) <= 3 and (height(t) <= 3 or is_chain(t)),
 'L3_h2c': lambda t: leaves(t) <= 3 and (height(t) <= 2 or is_chain(t)),
 'L3_NB1c': lambda t: leaves(t) <= 3 and nbranch(t) <= 1,
 'L2': lambda t: leaves(t) <= 2,
})
fams.update({
 'L3_o6c': lambda t: leaves(t) <= 3 and (order(t) <= 6 or is_chain(t)),
 'all_o6c': lambda t: order(t) <= 6 or is_chain(t),
 'L2_o7_L3_o6c': lambda t: leaves(t) <= 2 or (leaves(t) <= 3 and order(t) <= 6),
})
fams.update({
 'L2o7_tri': lambda t: leaves(t) <= 2 or (leaves(t) <= 3 and (order(t) <= 6 or maxdeg(t) == 3)),
 'L2o7_nest': lambda t: leaves(t) <= 2 or (leaves(t) <= 3 and (order(t) <= 6 or maxdeg(t) == 2)),
})
