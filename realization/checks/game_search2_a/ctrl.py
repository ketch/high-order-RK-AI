"""Negative controls for verify_exact (checker A of game_search2).
usage: python ctrl.py LIFT.json
 (1) verification at level k+1 (should not be admissible, or dim E short);
 (2) row ROW of A perturbed by delta at column 0 and -delta*eta_0/eta_1 at column 1 (A eta = C eta kept);
     should not be admissible at k.
"""
import sys, json
sys.set_int_max_str_digits(0)
from flint import fmpq
import chk_lift as cl
from fields import NF, QX, Q2, parse_poly
from verify_sys import verify_exact


def load(fn):
    L = json.load(open(fn)); k = L['k']
    g = parse_poly(L['field']); K = NF(g)
    if L.get('extension_D') is not None:
        Dp = parse_poly(L.get('extension_D')); Lf = QX(K, K.el(Dp))
        conv = lambda e: Q2(Lf, K.el(parse_poly(e[0])), K.el(parse_poly(e[1])))
        p, roots = cl.find_prime(g, Dp, seed=5)
    else:
        conv = lambda e: K.el(parse_poly(e))
        p, roots = cl.find_prime(g, seed=5)
    A = [[conv(x) for x in r] for r in L['A']]; c = [conv(x) for x in L['c']]; eta = [conv(x) for x in L['eta']]
    return k, A, c, eta, p, roots


def main():
    k, A, c, eta, p, roots = load(sys.argv[1])
    n = len(c)
    print("== control 0: unmodified, other prime", p)
    verify_exact(A, c, eta, k, p, roots)
    print("== control 1: level k+1 =", k + 1)
    verify_exact(A, c, eta, k + 1, p, roots)
    for row in (n - 1, n // 2):
        A2 = [list(r) for r in A]
        d = fmpq(1, 7)
        A2[row][0] = A2[row][0] + d
        A2[row][1] = A2[row][1] - eta[0] * d * eta[1].inv()
        print(f"== control 2: row {row+1} perturbed (A eta = C eta kept)")
        verify_exact(A2, c, eta, k, p, roots)


if __name__ == "__main__":
    main()
