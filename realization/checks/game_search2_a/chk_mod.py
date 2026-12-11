"""Checker A of game_search2, claim 3: stored modular plays (res/wm*.json) verified modulo P with own code,
and their first 15 stages compared with the own reduction of op20.json modulo P.
usage: python chk_mod.py op20.json WM.json [WM.json ...]
"""
import sys, json
from flint import fmpq, fmpq_poly
from fields import NF, QX, Q2, red
from verify_sys import verify_mod

QUINT = [48, -346, 72, 723, -738, 216]
P = 2147483579; K0 = 516618248; T0 = 1541377708


def rat(s):
    return fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s))


def opening_mod(fn):
    D = json.load(open(fn))
    Kk = NF(fmpq_poly(QUINT))
    L = QX(Kk, Kk.el(fmpq_poly([rat(s) for s in D['disc'][0]])))
    conv = lambda e: red(Q2(L, Kk.el(fmpq_poly([rat(s) for s in e[0]])), Kk.el(fmpq_poly([rat(s) for s in e[1]]))), P, [K0, T0])
    return [[conv(x) for x in r] for r in D['A']], [conv(x) for x in D['c']], [conv(x) for x in D['z']]


def main():
    Ao, co, zo = opening_mod(sys.argv[1])
    for fn in sys.argv[2:]:
        W = json.load(open(fn))
        assert W['P'] == P
        k, n = W['k'], W['stages']
        A = W['A']; eta = W['eta']; c = W['nodes']
        assert len(A) == n and len(eta) == n and len(c) == n
        print(f"{fn}: k = {k}, stages = {n}, stored d = {W['d']}, stored verify {W['verify']}")
        R = verify_mod(A, c, eta, k, P)
        dk = [R['dimE'][j] - (j + 1) for j in range(k + 1)]
        print(f"  dim E_k = {R['dimE'][-1]} (= stages: {R['dimE'][-1] == n}); admissible at k: {R['admissible']}; "
              f"A eta = C eta: {R['aeq']}; d_j = dim E_j - j - 1 = {dk} (stored {W['d']}, equal: {dk == W['d']})")
        # first 15 stages: same A block and nodes as the reduced opening; eta proportional to z
        sameA = all((A[i][j] - Ao[i][j]) % P == 0 for i in range(15) for j in range(15))
        samec = all((c[i] - co[i]) % P == 0 for i in range(15))
        lam = eta[0] * pow(zo[0], -1, P) % P
        prop = all((eta[i] - lam * zo[i]) % P == 0 for i in range(15))
        print(f"  first 15 stages: A block equal to the reduced opening {sameA}; nodes equal {samec}; eta proportional to z {prop}")
        # node repetition among all stages, for the record
        print(f"  distinct nodes: {len(set(x % P for x in c))} of {n}")


if __name__ == "__main__":
    main()
