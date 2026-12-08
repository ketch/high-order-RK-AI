"""Positivity step-size coefficient gamma(A,b) (LEADS.md, last section) for an exact method file; NOTES, Section 6.

u_k' = q_k (u_{k-1} - u_k); xi[j,l] = h q at stage j and cell k-l. P_i = coefficient of u_{k-i} in the new u_k.
A monomial is a chain of stages i0 > i1 > ... with a cell for each; in P_i the number of moves is i, the sign is (-1)^(stays), and
every monomial comes from one chain, so |coefficient| = b_{i0} a_{i0 i1} ... .
Lower bound: every negative monomial m of P_i is divided among positive monomials n of P_i with n = m minus one variable
(equal parts); if for all n the parts m -> n sum to at most C_n / delta, then P_i >= 0 on [0, delta]^N. Exact arithmetic.
Upper bound: a point of {0, delta}^N with P_i < 0 (random local search; the sign is checked exactly).
usage: python3 gamma_coeff.py methods/file.txt"""
import sys, random
from fractions import Fraction as F
def read(fn):
    E = [l.split() for l in open(fn) if l.strip() and l[0] != '#']; s = max(int(e[1]) for e in E)
    A = [[F(0)]*s for _ in range(s)]; b = [F(0)]*s
    for e in E:
        if e[0] == 'a': A[int(e[1])-1][int(e[2])-1] = F(e[3])
        else: b[int(e[1])-1] = F(e[2])
    return A, b
def monomials(A, b):
    """dict i -> {tuple of (stage, cell): (sign, C)}"""
    s = len(b); P = {i: {} for i in range(s + 1)}; P[0][()] = (1, F(1))
    def ext(m, C, stage, cell, sign):
        # the last variable (stage, cell) may move or stay
        for mv in (1, 0):
            c = cell + mv; sg = sign if mv else -sign
            assert m not in P[c]; P[c][m] = (sg, C)
            for j in range(stage):
                if A[stage][j] != 0: ext(m + ((j, c),), C*A[stage][j], j, c, sg)
    for i in range(s):
        if b[i] != 0: ext(((i, 0),), b[i], i, 0, 1)
    return P
def lower(P):
    """returns (delta, None) or (0, offending monomial)"""
    worst = None
    for i, M in P.items():
        load = {}
        for m, (sg, C) in M.items():
            if sg > 0: continue
            par = [n for n in (m[:k] + m[k+1:] for k in range(len(m))) if n in M and M[n][0] > 0]
            if not par: return F(0), (i, m)
            for n in par: load[n] = load.get(n, 0) + C/len(par)
        for n, v in load.items():
            r = M[n][1]/v; worst = r if worst is None else min(worst, r)
    return worst, None
def value(M, on, d):      # on: set of active variables, all equal to d
    t = 0.0
    for m, sg, C in M:
        if all(v in on for v in m): t += sg*C*d**len(m)
    return t
if __name__ == "__main__":
    A, b = read(sys.argv[1]); P = monomials(A, b); print('monomials', sum(len(M) for M in P.values()))
    # check of the expansion: sum of all P_i is 1 (constants are preserved): coefficients cancel in pairs
    tot = {}
    for M in P.values():
        for m, (sg, C) in M.items(): tot[m] = tot.get(m, 0) + sg*C
    assert tot[()] == 1 and all(v == 0 for m, v in tot.items() if m)
    d, bad = lower(P); print('lower bound for gamma:', d if len(str(d)) < 40 else '', float(d), 'offending monomial' if bad else '', bad or '')
    rng = random.Random(0); ub = None
    for i, M in P.items():
        if i == len(b): continue
        L = [(m, sg, float(C)) for m, (sg, C) in M.items()]; vs = sorted({v for m in M for v in m})
        for delta in (2.0, 1.5, 1.2, 1.0, .8, .6, .5, .4, .3, .2, .15, .1, .07, .05, .03, .02, .01):
            if ub is not None and delta >= ub: continue
            neg = False
            for rep in range(6):
                on = {v for v in vs if rng.random() < .5}; f = value(L, on, delta); imp = True
                while imp and f >= -1e-13:
                    imp = False
                    for v in rng.sample(vs, len(vs)):
                        g = value(L, on ^ {v}, delta)
                        if g < f - 1e-16: on ^= {v}; f = g; imp = True
                if f < -1e-13:
                    D = F(str(delta)); e = sum(sg*C*D**len(m) for m, (sg, C) in M.items() if all(v in on for v in m)); assert e < 0
                    ub = delta; wit = (i, sorted(on), float(e)); neg = True; break
            if not neg: break
    print('upper bound for gamma:', ub, 'P_i < 0 with i, active (stage-1, cell):', wit)
