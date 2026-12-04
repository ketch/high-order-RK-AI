"""Independent check (not using order1975_engine.py) of the tree/word claims in
lean/notes/butcher1975_blueprint.md, Sec. 1.2-1.4.

Trees are canonical nested sorted tuples; leaf = ().  Checks:
 (a) T' (Butcher's closure definition, [R] p.306) = rooted caterpillars with >= 2 vertices
     (each vertex has at most one non-leaf child), orders 2..MAXORD;
     #T' of order k = 2^(k-2) (bijection with words of length k-2).
 (b) Phi(t) from Butcher's recursion (3.2)-(3.5) on a generalized scheme (free c, d, a, b;
     stages 2..s) equals b^T (w d) for the word w of t (A = a, C = diag(c)), symbolically.
 (c) 1/gamma_{m,n}(t) from (3.6) equals the polynomial-model value
     int_0^1 (1-x)^n/n! * (w applied to x^m/m!) dx  (A = int_0^x, C = mult. by x),
     computed by explicit polynomial arithmetic (no closed formula), 1<=m<=5 and m=0, 0<=n<=5.
 (d) ordinary tableau (stage 1 with c_1 = 0, c = A 1): ordinary Phi (Sec. 2 recursion) equals
     generalized Phi with d = c on stages 2..s; gamma_{1,0} = gamma on T'.
"""
import itertools, sys
from fractions import Fraction as Fr
from math import factorial, comb
import sympy as sp

MAXORD = 11
LEAF = ()


def node(children):
    return tuple(sorted(children))


def order(t):
    return 1 + sum(order(u) for u in t)


# all rooted trees by order (canonical)
def all_trees(maxord):
    by = {1: {LEAF}}
    for k in range(2, maxord + 1):
        S = set()
        # children multisets of total order k-1: build via partitions using smaller trees
        def gen(rem, minkey, acc):
            if rem == 0:
                S.add(node(acc))
                return
            for o in range(1, rem + 1):
                for u in sorted(by[o]):
                    key = (o, u)
                    if minkey is not None and key < minkey:
                        continue
                    gen(rem - o, key, acc + [u])
        gen(k - 1, None, [])
        by[k] = S
    return by


def is_cat(t):
    nonleaf = [u for u in t if u != LEAF]
    return len(nonleaf) <= 1 and all(is_cat(u) for u in t)


def tprime(maxord):
    T = set()
    for l in range(0, maxord - 1):
        T.add(node([LEAF] * (1 + l)))
    changed = True
    while changed:
        changed = False
        for t in list(T):
            for l in range(0, maxord):
                u = node([t] + [LEAF] * l)
                if order(u) <= maxord and u not in T:
                    T.add(u); changed = True
    return T


def word_of(t):
    """word (outermost letter first) with spine(word) = t, for t in T'."""
    nonleaf = [u for u in t if u != LEAF]
    nleaf = len(t) - len(nonleaf)
    if not nonleaf:
        return ('C',) * (nleaf - 1)
    return ('C',) * nleaf + ('A',) + word_of(nonleaf[0])


by = all_trees(MAXORD)
counts = [len(by[k]) for k in range(1, MAXORD + 1)]
assert counts == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842][:MAXORD], counts
Tp = tprime(MAXORD)
ok = True
for k in range(2, MAXORD + 1):
    cats = {t for t in by[k] if is_cat(t)}
    tpk = {t for t in Tp if order(t) == k}
    if cats != tpk or len(tpk) != 2 ** (k - 2):
        ok = False
    words = {word_of(t) for t in tpk}
    if len(words) != len(tpk) or any(len(w) != k - 2 for w in words):
        ok = False
print(f"(a) T' = caterpillars with >=2 vertices, #T'_k = 2^(k-2), word_of injective with |w| = k-2, "
      f"orders 2..{MAXORD}: {ok}")
low = sorted([t for k in range(1, 6) for t in by[k] if t not in Tp], key=order)
print("    trees of order <= 5 outside T':", low)

# (b) symbolic Phi on generalized scheme, stages 2..s
s = 6
idx = list(range(2, s + 1))
c = {i: sp.Symbol(f'c{i}') for i in idx}
d = {i: sp.Symbol(f'd{i}') for i in idx}
b = {i: sp.Symbol(f'b{i}') for i in idx}
a = {(i, j): sp.Symbol(f'a{i}{j}') for i in idx for j in idx if j < i}


def phi_vec(t):
    """Butcher's varphi_i(t), i in idx, for t in T' via (3.3), (3.5)."""
    nonleaf = [u for u in t if u != LEAF]
    nleaf = len(t) - len(nonleaf)
    if not nonleaf:  # bush [tau^{1+l}]
        l = nleaf - 1
        return {i: sum((a[(i, j)] * c[j] ** l * d[j] for j in idx if j < i), sp.Integer(0)) for i in idx}
    l = nleaf
    ph = phi_vec(nonleaf[0])
    return {i: sum((a[(i, j)] * c[j] ** l * ph[j] for j in idx if j < i), sp.Integer(0)) for i in idx}


def Phi(t):
    nonleaf = [u for u in t if u != LEAF]
    nleaf = len(t) - len(nonleaf)
    if not nonleaf:
        l = nleaf - 1
        return sum(b[i] * c[i] ** l * d[i] for i in idx)
    ph = phi_vec(nonleaf[0])
    return sum(b[i] * c[i] ** nleaf * ph[i] for i in idx)


def act_word(w, v):
    for L in reversed(w):
        if L == 'A':
            v = {i: sum((a[(i, j)] * v[j] for j in idx if j < i), sp.Integer(0)) for i in idx}
        else:
            v = {i: c[i] * v[i] for i in idx}
    return v


okb = True
for t in Tp:
    if order(t) > 7:
        continue
    w = word_of(t)
    lhs = sp.expand(Phi(t))
    v = act_word(w, d)
    rhs = sp.expand(sum(b[i] * v[i] for i in idx))
    if sp.expand(lhs - rhs) != 0:
        okb = False
print(f"(b) Phi(t) [(3.2)-(3.5)] == b^T (w d) symbolically, s={s}, r(t)<=7: {okb}")


# (c) gamma_{m,n} from (3.6) vs polynomial model
def gamma_m0(t, m):
    nonleaf = [u for u in t if u != LEAF]
    nleaf = len(t) - len(nonleaf)
    if not nonleaf:
        l = nleaf - 1
        return (1 + l + m) * factorial(m)
    return (order(nonleaf[0]) + nleaf + m) * gamma_m0(nonleaf[0], m)


def gamma_mn(t, m, n):
    r = order(t)
    return Fr(factorial(r + m + n - 1), factorial(r + m - 1)) * gamma_m0(t, m)


def model_value(w, m, n):
    poly = {m: Fr(1, factorial(m))}
    for L in reversed(w):
        if L == 'A':
            poly = {k + 1: v / (k + 1) for k, v in poly.items()}
        else:
            poly = {k + 1: v for k, v in poly.items()}
    # int_0^1 (1-x)^n/n! x^k dx by binomial expansion
    tot = Fr(0)
    for k, v in poly.items():
        tot += v * sum(Fr(comb(n, j) * (-1) ** j, k + j + 1) for j in range(n + 1)) / factorial(n)
    return tot


okc = True
for t in Tp:
    if order(t) > 10:
        continue
    w = word_of(t)
    for m in range(1, 6):
        for n in range(0, 6):
            if 1 / gamma_mn(t, m, n) != model_value(w, m, n):
                okc = False
print(f"(c) 1/gamma_mn(t) [(3.6)] == model value, r(t)<=10, 1<=m<=5, 0<=n<=5: {okc}")
# m = 0 is outside Butcher's range; check the closed recursion lamG*catMom extends to m = 0
okc0 = True
for t in Tp:
    if order(t) > 10:
        continue
    w = word_of(t)
    for n in range(6):
        # blueprint formula lamG(0,w)*catMom(n,|w|)
        lam = Fr(1, 1)
        L = 0
        for Lt in reversed(w):
            if Lt == 'A':
                lam /= (L + 0 + 1)
            L += 1
        val = lam * Fr(factorial(len(w)), factorial(n + len(w) + 1))
        if val != model_value(w, 0, n):
            okc0 = False
print(f"(c') m=0: lamG(0,w)*catMom(n,|w|) == model value (d <-> 1): {okc0}")


# (d) ordinary tableau
so = 6
oidx = list(range(1, so + 1))
A = {(i, j): sp.Symbol(f'A{i}{j}') for i in oidx for j in oidx if j < i}
B = {i: sp.Symbol(f'B{i}') for i in oidx}
cc = {i: sum((A[(i, j)] for j in oidx if j < i), sp.Integer(0)) for i in oidx}


def ophi(t):
    if t == LEAF:
        return {i: cc[i] for i in oidx}
    chs = [ophi(u) for u in t]
    return {i: sum((A[(i, j)] * sp.prod([ch[j] for ch in chs]) for j in oidx if j < i), sp.Integer(0)) for i in oidx}


def oPhi(t):
    chs = [ophi(u) for u in t]
    return sum(B[i] * sp.prod([ch[i] for ch in chs]) for i in oidx)


def gamma(t):
    return order(t) * (sp.prod([gamma(u) for u in t]) if t else 1)


subs = {}
for i in idx:
    subs[c[i]] = cc[i]; subs[d[i]] = cc[i]; subs[b[i]] = B[i]
    for j in idx:
        if j < i:
            subs[a[(i, j)]] = A[(i, j)]
okd = True
for t in Tp:
    if order(t) > 6:
        continue
    if sp.expand(oPhi(t) - Phi(t).subs(subs, simultaneous=True)) != 0:
        okd = False
    if gamma(t) != gamma_mn(t, 1, 0):
        okd = False
print(f"(d) ordinary Phi == generalized Phi with d=c (stages 2..{so}), r(t)<=6; gamma_10 == gamma: {okd}")
for t in Tp:
    if order(t) <= 10 and gamma(t) != gamma_mn(t, 1, 0):
        okd = False
print(f"    gamma_10 == gamma for r(t)<=10: {okd}")
sys.exit(0 if (ok and okb and okc and okc0 and okd) else 1)
