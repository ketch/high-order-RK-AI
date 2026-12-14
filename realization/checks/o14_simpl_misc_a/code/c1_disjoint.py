"""Claim 1: disjointness of the round-seven scale-zero places (467) from the zero-scale Newton places.

The zero-scale Newton places (v(c) > 0) lie over k = 1, k = infinity and the roots of q = 6k^2-15k+10
(c1_newton.py).  The round-seven scale-zero places lie over finite k given by
  group 0 (110 branches) and group 1 (80): squarefree h(k) mod p = 1000003 (boundary.json, data),
  group 2 (12): k in F_p[y]/h(y), y = k + D; exactly, k is a root of the sextic below,
  cubics 10k^3-7k^2+7k-1 and 6k^3-9k^2-3k+1 (3 + 3 branches),
  n1 = n2 = 0 group (24): (2k-1)(3k^2-3k-1) = 0 (exact), residue data in boundary.json 'third'.
If a lifted point had k = 1 or q(k) = 0, its residue would be a common root of h and (k-1) q(k) mod p.
So 'unit mod p' of (k-1) q(k) in the residue algebra excludes it for the lifts [X mod p + P].
Reads boundary.json as data only.
"""
import json
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parents[4]
P = 1000003
k = sp.symbols("k")
q = 6 * k**2 - 15 * k + 10


def trim(a):
    a = [x % P for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def pmod(a, b):
    a = trim(a); b = trim(b)
    inv = pow(b[-1], P - 2, P)
    while len(a) >= len(b):
        f = a[-1] * inv % P
        s = len(a) - len(b)
        for i, x in enumerate(b):
            a[s + i] = (a[s + i] - f * x) % P
        a = trim(a)
    return a


def pgcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        a, b = b, pmod(a, b)
    return a


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % P
    return r


def compose(coeffs_in_k, kel, h):
    """evaluate an integer polynomial (ascending coefficients) at the residue-algebra element kel mod h"""
    r = []
    for c in reversed(coeffs_in_k):
        r = pmod(pmul(r, kel), h) if r else []
        r = (r + [0]) if not r else r
        r[0] = (r[0] + c) % P
        r = trim(r)
    return r


def is_unit(el, h):
    return len(pgcd(el, h)) == 1   # gcd is a nonzero constant


def main():
    d = json.loads((ROOT / "cgpt/order14-24/bb/round7/boundary.json").read_text())
    tk = sp.Poly(sp.expand((k - 1) * q), k).all_coeffs()[::-1]
    tk = [int(c) for c in tk]
    ok = True
    for name, g in [("group0 (110)", d["zero"][0]), ("group1 (80)", d["zero"][1])]:
        h = trim(g["h"])
        assert len(h) - 1 == len(g["x"]), name           # degree = number of branches
        assert len(pgcd(h, [ (h[i+1]*(i+1)) % P for i in range(len(h)-1)])) == 1, name  # squarefree
        gg = pgcd(h, tk)
        print(name, "deg h =", len(h) - 1, " gcd(h, (k-1)q) mod p has degree", len(gg) - 1)
        ok &= len(gg) == 1
    for name, g in [("group2 (12)", d["zero"][2]), ("third (24)", d["third"])]:
        h = trim(g["h"])
        kel = trim(g["k"])
        val = compose(tk, kel, h)
        u = is_unit(val, h)
        print(name, "deg h =", len(h) - 1, " (k-1)q(k) unit in F_p[y]/h:", u)
        ok &= u
    # exact supports
    sextic = 360*k**6 - 918*k**5 + 585*k**4 + 66*k**3 - 9*k**2 - 6*k + 1
    for name, f in [("sextic (group2)", sextic), ("cubic 10k^3-7k^2+7k-1", 10*k**3 - 7*k**2 + 7*k - 1),
                    ("cubic 6k^3-9k^2-3k+1", 6*k**3 - 9*k**2 - 3*k + 1),
                    ("(2k-1)(3k^2-3k-1)", (2*k - 1) * (3*k**2 - 3*k - 1))]:
        r1 = f.subs(k, 1)
        rq = sp.resultant(f, q, k)
        print(name, " f(1) =", r1, " Res(f, q) =", rq)
        ok &= (r1 != 0 and rq != 0)
    # consistency: group2's k is a root of the sextic mod p (k-element satisfies the sextic in F_p[y]/h)
    g2 = d["zero"][2]
    sc = [int(c) for c in sp.Poly(sextic, k).all_coeffs()[::-1]]
    print("group2: sextic(k) == 0 in F_p[y]/h:", compose(sc, trim(g2["k"]), trim(g2["h"])) == [])
    th = d["third"]
    tc = [int(c) for c in sp.Poly(sp.expand((2*k - 1) * (3*k**2 - 3*k - 1)), k).all_coeffs()[::-1]]
    print("third: (2k-1)(3k^2-3k-1) == 0 in F_p[y]/h:", compose(tc, trim(th["k"]), trim(th["h"])) == [])
    # positive control: an algebra whose k is 1 must be reported as non-unit
    hc = trim([P - 2, 0, 1])           # y^2 - 2
    print("control: k = 1 in F_p[y]/(y^2-2) gives unit?", is_unit(compose(tk, [1], hc), hc), "(expect False)")
    print("ALL OK" if ok else "FAILED")


if __name__ == "__main__":
    main()
