"""family.py (check A of ../../constants_diag/NOTES.md, Section 1.4).

An explicit family of event sequences for every g >= 4, h >= 3, replayed against the rules of ../../growth13/NOTES.md Section 2
(and the base rules (a), (b), (c), L1-L4 of ../../superlinear/step_two/NOTES.md, as encoded in count13), written here from the
statements, not from count13.py or count_big.py.  The family is valid in the most restrictive scenario cap0F (x <= 0 at every state
with no alpha left, kappa >= 1), hence in every scenario whose caps act only at states with no alpha left (they are all >= 0
there).  Its value is 2g^2 + 2gh - 8g - h + 3.

Family (cap0F):   A+ B+ B+ | A+ r+ r+ r+ | for j = 3..g-1: A+ (r+)^(2j) | (h-3) times: B+ (r+)^(2(g-1)) |
                  for j = g-2 down to 0: rd (r+)^(2j+1) | A0 r+ B0
Events: A+ new alpha (kappa+1), A0 old alpha (X = 1), B+/r+ new beta/rho, rd down rho (kappa-1, X = 1), B0 beta without effect.

Then compares with the count tables of ../../constants_diag/res1/*.json (T = min(count table, N1, N2)) for 4 <= g, 3 <= h, g + h <= 80.
python3 -B family.py"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
RES = HERE.parents[1]/'constants_diag'/'res1'

def family(g, h):
    ev = ['A+', 'B+', 'B+', 'A+', 'r+', 'r+', 'r+']
    for j in range(3, g):
        ev += ['A+'] + ['r+']*(2*j)
    for _ in range(h - 3):
        ev += ['B+'] + ['r+']*(2*(g - 1))
    for j in range(g - 2, -1, -1):
        ev += ['rd'] + ['r+']*(2*j + 1)
    ev += ['A0', 'r+', 'B0']
    return ev

def replay(ev, g, h, cap_noalpha=None, cap_exhausted=None):
    """Check every rule along the sequence; return the number of new stages.  Raises AssertionError on a violation.
    cap_noalpha(kappa, no_beta_left): cap on the further new stages at states with no alpha left and kappa >= 1 (None: no cap).
    Rules (state: X, kappa, alphas left, betas left, betas used, rows while X = 0 (as a list of kinds), run = new stages in the
    present exact block, run0 = new stages since the last alpha/down stage):"""
    X, kap, fr, bl, bu, run, run0 = 0, 0, g, h, 0, 0, 0
    rows = []            # kinds of the first three rows of R_k while X = 0 ('a' alpha, 'b' beta, 'r' rho)
    au = bb = nr = 0     # alphas, betas, rows of R_k while X = 0
    fxi = False
    states = []          # (state data, index) to check caps afterwards
    newcount = []        # cumulative number of new stages after each event
    n = 0
    def record(i):
        states.append((X, kap, fr, bl, i))
    record(0)
    for i, e in enumerate(ev, 1):
        if e in ('A+', 'A0'):
            assert fr > 0, (i, e, 'no alpha left')
            fr -= 1; run = 0; run0 = 0
            if e == 'A+':
                kap += 1; n += 1
                if not X:
                    au += 1; nr += 1
                    if len(rows) < 3: rows.append('a')
            else:
                X = 1; rows = None
        else:
            b = e[0] == 'B'
            # (a): while X = 0 no row of R_k before the first alpha (kappa = 0 and X = 0 means no alpha yet)
            assert X or kap > 0, (i, e, '(a)')
            # (b): the first last stage of R_(k+1) is a beta: a rho needs a beta before it
            assert b or bu > 0, (i, e, '(b)')
            if b:
                assert bl > 0, (i, e, 'no beta left')
                # last: the last beta comes after the last alpha
                assert not (bl == 1 and fr > 0), (i, e, 'last')
            kind = e[1]
            if kind == '+':
                n += 1
                if not b: run += 1
                else: run = 0
                run0 += 1
                if not X:
                    # fxi: first three rows alpha, beta, rho (X = 0)
                    if rows == ['a', 'b'] and nr == 2 and not b: fxi = True
                    nr += 1; bb += b
                    if len(rows) < 3: rows.append('b' if b else 'r')
            elif kind == 'd':
                assert kap > 0, (i, e, 'down needs kappa >= 1')
                if not X and not b:
                    # m2 / Lemma 6': X = 0, two alpha, two beta: a rho down stage needs <= 6 rows before it
                    assert not (au == 2 and bb == 2 and nr + 1 > 7), (i, e, "Lemma 6'")
                    # abr: rows alpha, beta, then a rho is not a down stage
                    assert not (rows == ['a', 'b'] and nr == 2), (i, e, 'abr')
                X = 1; rows = None; kap -= 1; run = 0; run0 = 0
            elif kind == '0':
                # (c): while X = 0 every row is new
                assert X and b, (i, e, '(c): B0 needs X != 0')
                run = 0
            else:
                raise ValueError(e)
            if b: bl -= 1; bu += 1
        # L1: an exact block has at most 2 kappa + 1 new stages, 2 kappa while X = 0
        assert run <= (2*kap + 1 if X else 2*kap), (i, e, 'L1', run, kap)
        # L2: kappa = 0: at most one new stage between alpha/down stages
        assert not (kap == 0 and run0 > 1), (i, e, 'L2')
        if not X:
            assert not (au == 1 and nr > 3), (i, e, 'L4')                     # L4 strong
            assert not (bb == 1 and nr - au > 2), (i, e, 'L3')                # L3 with 2
            assert not (au == 2 and bb == 2 and nr > 7), (i, e, 'm2')
            assert not (au == 2 and bb == 3 and nr > 11), (i, e, 'm3')
        newcount.append(n)
        record(i)
    assert fr == 0 and bl == 0, 'not all alpha and beta used'
    total = n
    cum = [0] + newcount
    for (Xs, ks, frs, bls, i) in states:
        rest = total - cum[i]
        if fxi and ks == 0 and i > 0:
            assert rest == 0, ('fxi', i)
        if frs == 0 and ks == 1:                                                   # l45
            assert rest <= (4 if bls else 2), ('l45', i, rest)
        if frs == 0 and ks >= 1 and cap_noalpha is not None:
            c = cap_noalpha(ks, bls == 0)
            if c is not None: assert rest <= c, ('cap', i, ks, rest, c)
    return total

if __name__ == '__main__':
    cap0F = lambda kap, nobeta: 0
    bad = 0
    for g in range(4, 61):
        for h in range(3, 61):
            v = replay(family(g, h), g, h, cap0F)
            if v != 2*g*g + 2*g*h - 8*g - h + 3: bad += 1
    print('family valid under cap0F (all rules) for 4 <= g, 3 <= h <= 60; value = 2g^2 + 2gh - 8g - h + 3 at every pair:', bad == 0, flush=True)
    # negative controls: the replay must reject sequences that break a rule
    try:
        ev = family(6, 6); ev = ev[:12] + ['r+'] + ev[12:]      # seven new rho in the kappa = 3 block with X = 0
        replay(ev, 6, 6, cap0F); print('negative control L1: NOT rejected')
    except AssertionError as e: print('negative control L1 rejected:', e.args[0])
    try:
        ev = family(6, 6); ev = ev[:-3] + ['B0', 'A0', 'r+']   # last beta before the last alpha (and B0 after A0 removed)
        replay(ev, 6, 6, cap0F); print('negative control last: NOT rejected')
    except AssertionError as e: print('negative control last rejected:', e.args[0])
    try:
        # move the descent after the last alpha: ascent uses all g alphas, then descent with no alpha left (cap0F forbids)
        g, h = 6, 6
        ev = ['A+', 'B+', 'B+', 'A+', 'r+', 'r+', 'r+'] + sum([['A+'] + ['r+']*(2*j) for j in range(3, g + 1)], [])
        ev += sum([['B+'] + ['r+']*(2*g) for _ in range(h - 3)], []) + ['B+']
        replay(ev, g, h, cap0F); print('negative control cap0F: NOT rejected')
    except AssertionError as e: print('negative control cap0F rejected:', e.args[0])
    # comparison with the tables of the author's C++ count (T = min(count, N1, N2))
    fam = lambda g, h: 2*g*g + 2*g*h - 8*g - h + 3
    for scen in ['none', 'stored', 'thm11', 'H1', 'capk', 'cap0', 'capkF', 'cap0F']:
        T = json.load(open(RES/('%s_S80_K2500.json' % scen)))['T']
        P = [(g, h) for g in range(4, 78) for h in range(3, 78) if g + h <= 80]
        below = [(g, h, T[g][h], fam(g, h)) for g, h in P if T[g][h] < fam(g, h)]
        eq = sum(T[g][h] == fam(g, h) for g, h in P)
        print('%-7s table >= family at all %d pairs (4 <= g, 3 <= h, g+h <= 80): %s; equal at %d pairs' % (scen, len(P), not below, eq), below[:3])
    # the shape claimed in NOTES 1.4 (fit exact for 10 <= g, h, g + h <= 80)
    forms = {'none': lambda g, h: 2*g*g + 2*g*h - 2*g + h - 5, 'stored': lambda g, h: 2*g*g + 2*g*h - 2*g + h - 7,
             'thm11': lambda g, h: 2*g*g + 2*g*h - 3*g + h - 3, 'H1': lambda g, h: 2*g*g + 2*g*h - 4*g + h - 3,
             'capk': lambda g, h: 2*g*g + 2*g*h - 4*g + h - 4, 'cap0': lambda g, h: 2*g*g + 2*g*h - 4*g + h - 4,
             'capkF': lambda g, h: 2*g*g + 2*g*h - 8*g - h + 4, 'cap0F': lambda g, h: 2*g*g + 2*g*h - 8*g - h + 3}
    for scen, F in forms.items():
        T = json.load(open(RES/('%s_S80_K2500.json' % scen)))['T']
        P = [(g, h) for g in range(10, 71) for h in range(10, 71) if g + h <= 80]
        print('%-7s NOTES 1.4 closed form exact at all %d pairs 10 <= g, h, g+h <= 80: %s' % (scen, len(P), all(T[g][h] == F(g, h) for g, h in P)))
