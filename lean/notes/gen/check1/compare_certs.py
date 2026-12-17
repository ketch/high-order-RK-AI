"""Compare the tableaux in lean/RKGen/Small/CertP*.lean with the stored method files they name.
Own parser (independent of gen_small.py / gen_cert.py). For each p = 3..12: the file named in the
docstring exists, its md5 matches, the Lean A (s x s) and b agree entry by entry with the file
(entries not listed are 0), A is strictly lower triangular, s equals construction(p) (= Ngen p),
the Lean p field equals the order, and the method satisfies all rooted-tree conditions through order p
over Q (own evaluator, unordered trees) and fails some condition of order p+1.
Usage: python3 lean/notes/gen/check1/compare_certs.py
"""
import hashlib
import re
from fractions import Fraction as Fr
from pathlib import Path

root = Path(__file__).resolve().parents[4]
NGEN = {3: 3, 4: 5, 5: 7, 6: 11, 7: 16, 8: 19, 9: 22, 10: 28, 11: 35, 12: 39}  # NgenTable.lean / construction(p)

def lean_vals(txt):
    out = []
    for sgn, n, d in re.findall(r"q([pm])\s+(\d+)\s+(\d+)", txt):
        assert int(d) != 0
        out.append(Fr(int(n), int(d)) * (1 if sgn == "p" else -1))
    return out

def read_method(path):
    A, b = {}, {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        tok = line.split()
        if tok[0] == "a":
            A[(int(tok[1]), int(tok[2]))] = Fr(tok[3])
        elif tok[0] == "b":
            b[int(tok[1])] = Fr(tok[2])
        else:
            raise ValueError(line)
    return A, b

# rooted trees (unordered) as sorted tuples of children
def trees(n, memo={}):
    if n in memo: return memo[n]
    res = set()
    if n == 1:
        res.add(())
    else:
        for parts in forests(n - 1):
            res.add(parts)
    memo[n] = sorted(res)
    return memo[n]

def forests(m):
    # multisets of trees with total order m, as sorted tuples
    out = set()
    def rec(rem, cur):
        if rem == 0:
            out.add(tuple(sorted(cur))); return
        for k in range(1, rem + 1):
            for t in trees(k):
                if not cur or (order(t), t) >= (order(cur[-1]), cur[-1]):  # nondecreasing: each multiset once
                    rec(rem - k, cur + [t])
    rec(m, [])
    return out

def order(t): return 1 + sum(order(c) for c in t)
def gamma(t):
    g = order(t)
    for c in t: g *= gamma(c)
    return g

def check_order(A, b, s, p):
    memo = {}
    def phi(t):  # stage weights vector
        if t in memo: return memo[t]
        v = [Fr(1)] * s
        for c in t:
            pc = phi(c)
            Ac = [sum(A[i][j] * pc[j] for j in range(i)) for i in range(s)]
            v = [v[i] * Ac[i] for i in range(s)]
        memo[t] = v
        return v
    ok = all(sum(b[i] * phi(t)[i] for i in range(s)) == Fr(1, gamma(t)) for k in range(1, p + 1) for t in trees(k))
    fails_next = any(sum(b[i] * phi(t)[i] for i in range(s)) != Fr(1, gamma(t)) for t in trees(p + 1))
    return ok, fails_next

# sanity of tree enumeration (positive control): counts of rooted trees 1,1,2,4,9,20,48,115,286,719,1842,4766,12486
assert [len(trees(k)) for k in range(1, 14)] == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486]

allok = True
for p in range(3, 13):
    f = root / "lean" / "RKGen" / "Small" / f"CertP{p}.lean"
    txt = f.read_text()
    m = re.search(r"from `(realization/[^`]+)` \(md5 ([0-9a-f]+)\), order (\d+)", txt)
    src, md5, ordr = m.group(1), m.group(2), int(m.group(3))
    srcp = root / src
    md5ok = hashlib.md5(srcp.read_bytes()).hexdigest() == md5
    s = int(re.search(r"\n  s := (\d+)", txt).group(1))
    pl = int(re.search(r"\n  p := (\d+)", txt).group(1))
    Atxt = txt[txt.index("  A := ["):txt.index("  b := [")]
    btxt = txt[txt.index("  b := ["):txt.index("  B := [")]
    Al, bl = lean_vals(Atxt), lean_vals(btxt)
    assert len(Al) == s * s and len(bl) == s, (p, len(Al), len(bl))
    AL = [Al[i * s:(i + 1) * s] for i in range(s)]
    Af, bf = read_method(srcp)
    AF = [[Af.get((i + 1, j + 1), Fr(0)) for j in range(s)] for i in range(s)]
    BF = [bf.get(i + 1, Fr(0)) for i in range(s)]
    assert max(i for i, j in Af) <= s and max(bf) <= s
    same = AL == AF and bl == BF
    lower = all(AL[i][j] == 0 for i in range(s) for j in range(i, s))
    ok, fn = check_order(AL, bl, s, p)
    good = md5ok and same and lower and s == NGEN[p] and pl == p == ordr and ok and fn
    allok &= good
    print(f"p={p:2d} s={s:2d} file={src.split('/')[-1]:28s} md5ok={md5ok} entries_equal={same} strict_lower={lower} "
          f"s==Ngen={s == NGEN[p]} order_p_holds={ok} order_p+1_fails={fn}")
print("ALL OK" if allok else "MISMATCH")
