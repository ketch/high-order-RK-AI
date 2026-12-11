"""Checker B: recompute the lower bound of NOTES.md Section 3.6 (Theorem 3 + Lemma 1 + cut inequality (I)/(II))
from the stated inequalities only, and the identity [t,[t,J^2]] = 6 J^4.

Constraints used on the sequences d_l = dim F_l and dh_k = dim Fhat_k (same for both):
  d_0 = d_1 = 0, d_2 >= d2min (0 = worst branch, START/END allowed)
  d_{l+1} >= d_l                            (F_l increasing)
  d_{j+2} >= d_j + 1   for 1 <= j <= p-1     (Lemma 1)
  d_{j+4} - d_j >= delta(j) for 2(j+4) <= p-1, delta(j) = least integer delta >= 0 with (delta+1)(delta+6) >= j+1
Bound: n >= max over l + k = p - 1 of
  (I)  l + 1 + d_l + dh_k  (needs 2l <= p-1),   (II) d_l + k + 1 + dh_k (needs 2k <= p-1).
The least sequences satisfying difference constraints are computed by a forward pass (all constraints go
from lower to higher index).
"""
import math, sys
import sympy as sp

def least_seq(p, d2min=0):
    L = p + 1
    d = [0] * (L + 1)
    for i in range(2, L + 1):
        v = d[i - 1]
        if i == 2:
            v = max(v, d2min)
        if i - 2 >= 1 and i - 2 <= p - 1:
            v = max(v, d[i - 2] + 1)
        j = i - 4
        if j >= 0 and 2 * (j + 4) <= p - 1:
            delta = max(0, int((math.sqrt(4 * j + 29) - 7) / 2) - 2)
            while (delta + 1) * (delta + 6) < j + 1:
                delta += 1
            assert delta == 0 or delta * (delta + 5) < j + 1
            v = max(v, d[j] + delta)
        d[i] = v
    return d

def bound(p, d2min=0):
    d = least_seq(p, d2min)
    best = 0
    for l in range(0, p):
        k = p - 1 - l
        if 2 * l <= p - 1:
            best = max(best, l + 1 + d[l] + d[k])
        if 2 * k <= p - 1:
            best = max(best, d[l] + k + 1 + d[k])
    return best

if __name__ == '__main__':
    # identity on polynomials
    t = sp.Symbol('t')
    Jf = lambda P: sp.integrate(P, (t, 0, t))
    Js = lambda P: sp.integrate(P, (t, t, 1))
    ok = True
    for k in range(0, 25):
        P = t ** k
        lhs = t * t * Jf(Jf(P)) - 2 * t * Jf(Jf(t * P)) + Jf(Jf(t * t * P))
        ok &= sp.expand(lhs - 6 * Jf(Jf(Jf(Jf(P))))) == 0
        lhs = t * t * Js(Js(P)) - 2 * t * Js(Js(t * P)) + Js(Js(t * t * P))
        ok &= sp.expand(lhs - 6 * Js(Js(Js(Js(P))))) == 0
        for m in range(1, 5):
            Q1 = P
            for _ in range(m):
                Q1 = Jf(Q1)
            Q2 = t * P
            for _ in range(m):
                Q2 = Jf(Q2)
            Q3 = P
            for _ in range(m + 1):
                Q3 = Jf(Q3)
            ok &= sp.expand(t * Q1 - Q2 - m * Q3) == 0
    print("[t,[t,J^2]] = 6 J^4, [t,[t,J*^2]] = 6 J*^4 and [t,J^m] = m J^{m+1} on t^k, k <= 24:", ok)

    first = None
    for p in range(3, 1001):
        B = bound(p)
        if first is None and B > p - 1:
            first = p
        if p in (56, 57, 58, 60, 100, 200, 500, 1000):
            print(f"p = {p}: bound {B} (worst branch, d_2 >= 0); with d_2, dh_2 >= 1: {bound(p, 1)};"
                  f" ratio to p^1.5: {B / p ** 1.5:.4f}")
    print("first p with bound > p-1:", first)
    for p in (10 ** 4, 10 ** 5, 10 ** 6):
        B = bound(p)
        print(f"p = {p}: bound {B}, ratio {B / p ** 1.5:.4f}; 1/(3*2^1.5) = {1 / (3 * 2 ** 1.5):.5f}")
