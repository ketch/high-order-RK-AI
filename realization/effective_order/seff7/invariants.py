"""Effective-order conditions on a cut-closed family of trees, written in terms of alpha alone (beta eliminated).
alpha(t) are free symbols a<k> (alpha(.) = 1); beta on family trees of orders 2..p-1 (beta(.) = 0) is solved
order by order from pivot rows of L_n; the remaining rows give the conditions, polynomials in the a's.
Usage (module): conditions(fam, p) -> list of (order, sympy expr), dict tree -> symbol."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from trees import trees_of_order, coproduct, order, gamma
from famcount import fams
import sympy as sp

def conditions(fam, p):
    T = [t for n in range(1, p + 1) for t in trees_of_order(n) if fam(t)]
    asym = {}; bsym = {}
    al = {(): sp.Integer(1)}
    for k, t in enumerate(T):
        if t != ():
            asym[t] = sp.Symbol(f"a{k}"); al[t] = asym[t]
    be = {(): sp.Integer(0)}
    for k, t in enumerate(T):
        if 2 <= order(t) <= p - 1:
            bsym[t] = sp.Symbol(f"z{k}"); be[t] = bsym[t]
    e = {t: sp.Rational(1, gamma(t)) for t in T}
    def E(t):
        q = 0
        for (f, tr), m in coproduct(t).items():
            pa = sp.Integer(m); pb = sp.Integer(m)
            for u in f:
                pa *= al[u]; pb *= be.get(u, 0)  # beta on order p cancels
            if tr is None:
                q += pa - pb
            else:
                q += pa * be.get(tr, 0) - pb * e[tr]
        return sp.expand(q)
    sol = {}
    conds = []
    for n in range(1, p + 1):
        rows = [t for t in T if order(t) == n]
        eqs = [sp.expand(E(t).subs(sol)) for t in rows]
        unk = [bsym[u] for u in T if order(u) == n - 1 and u in bsym]
        if unk:
            # linear in unk with constant coefficients
            M = sp.Matrix([[sp.diff(q, x) for x in unk] for q in eqs])
            assert all(v.is_number for v in M), "nonconstant coefficient"
            # choose pivot rows greedily
            piv = []; cur = sp.zeros(0, len(unk))
            for i in range(len(rows)):
                trial = cur.col_join(M[i, :])
                if trial.rank() > cur.rank():
                    piv.append(i); cur = trial
            assert len(piv) == len(unk)
            s = sp.solve([eqs[i] for i in piv], unk, dict=True)[0]
            sol.update({k: sp.expand(v) for k, v in s.items()})
            for i in range(len(rows)):
                if i not in piv:
                    conds.append((n, rows[i], sp.expand(eqs[i].subs(s))))
        else:
            for i in range(len(rows)):
                conds.append((n, rows[i], eqs[i]))
    return conds, asym

if __name__ == "__main__":
    fam = fams[sys.argv[1]]; p = int(sys.argv[2])
    conds, asym = conditions(fam, p)
    inv = {v: k for k, v in asym.items()}
    for n, t, q in conds:
        print(n, t, len(sp.Add.make_args(q)), "terms:", q if len(str(q)) < 400 else str(q)[:400] + " ...")
    print("# symbols:", {str(v): k for k, v in asym.items()})
