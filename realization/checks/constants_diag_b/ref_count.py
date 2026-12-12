"""ref_count.py (check B of constants_diag): own implementation of the event-model count N(g,h) of growth13/NOTES.md, Section 2,
with the rules of [S2] Sections 3-4 and the six flags of growth13 ('last', 'm2', 'm3', 'l45', 'fxi', 'abr'), and terminal caps.
Written from the rule list; full (unreduced) state, plain memoized recursion.  Used as the reference for the C++ program
own_count.cpp on small g + h, and compared with growth13/count13.py (the checked program) on g + h <= 12.

State (tuple): X, kap, fa, fb, nb, run, run0, au, rows, fx
  X     0 while no row of R_k acts as zero (X(s) = 0), else 1
  kap   kappa = dim Z - dim W
  fa,fb alphas / betas still to come;  nb = betas used so far
  run   new stages in the current exact block (reset by alpha, down, beta);  run0 = new stages since the last alpha or down stage
  au, rows  alphas used, rows so far (meaningful only while X = 0; then every row is new)
  fx    the first three rows were alpha, beta, rho (rule fxi)
Events (weight = 1 if new):
  alpha new (A+), alpha old (A0: X becomes 1)
  only if X = 1 or kap > 0 (rule (a)):
    for a beta (needs fb > 0; with 'last' the last beta cannot come while an alpha is left) or a rho (needs nb > 0, rule (b)):
      new (run: reset by a beta, +1 by a rho);  down if kap > 0 (X = 1, kap - 1);  beta without effect (B0) only if X = 1 (rule (c)).
Constraints on the state after an event:
  L1 run <= 2 kap + 1 (X = 1), <= 2 kap (X = 0);  L2 kap = 0 => run0 <= 1;
  X = 0: L4 au = 1 => rows <= 3;  L3 nb = 1 => rows - au <= 2;  m2: (au, nb) = (2, 2) => rows <= 7;  m3: (2, 3) => rows <= 11;
  m2 (Lemma 6'): no rho down stage at (au, nb) = (2, 2), X = 0, when rows + 1 > 7;  abr: no rho down stage right after rows alpha, beta.
Value at a state: largest number of further new stages; fxi: 0 at a state with fx and kap = 0; caps at states with no alpha left:
  l45: kap = 1: <= 4 (<= 2 if no beta left);  scenario caps cap(kap, no_beta_left) (None = no cap)."""
import sys
from functools import lru_cache
sys.setrecursionlimit(1 << 20)
ALL = ('last', 'm2', 'm3', 'l45', 'fxi', 'abr')

def make(flags=ALL, cap=None):
    F = set(flags)
    rowb = {}
    if 'm2' in F: rowb[(2, 2)] = 7
    if 'm3' in F: rowb[(2, 3)] = 11

    def ok(st):
        X, kap, fa, fb, nb, run, run0, au, rows, fx = st
        if run > (2*kap + 1 if X else 2*kap): return False
        if kap == 0 and run0 > 1: return False
        if X == 0:
            if au == 1 and rows > 3: return False
            if nb == 1 and rows - au > 2: return False
            if rows > rowb.get((au, nb), 1 << 30): return False
        return True

    def moves(st):
        X, kap, fa, fb, nb, run, run0, au, rows, fx = st
        out = []
        if fa > 0:
            out.append((1, (X, kap + 1, fa - 1, fb, nb, 0, 0, au + 1 if X == 0 else 0, rows + 1 if X == 0 else 0, fx)))
            out.append((0, (1, kap, fa - 1, fb, nb, 0, 0, 0, 0, fx)))
        if X == 0 and kap == 0:
            return out
        for isb in (True, False):
            if isb:
                if fb == 0: continue
                if 'last' in F and fb == 1 and fa > 0: continue
                fb2, nb2 = fb - 1, nb + 1
            else:
                if nb == 0: continue
                fb2, nb2 = fb, nb
            fx2 = fx
            if 'fxi' in F and X == 0 and not isb and au == 1 and nb == 1 and rows == 2: fx2 = True
            out.append((1, (X, kap, fa, fb2, nb2, 0 if isb else run + 1, run0 + 1, au, rows + 1 if X == 0 else 0, fx2)))
            if kap > 0:
                forbid = False
                if X == 0 and not isb:
                    if 'm2' in F and au == 2 and nb == 2 and rows + 1 > 7: forbid = True
                    if 'abr' in F and au == 1 and nb == 1 and rows == 2: forbid = True
                if not forbid:
                    out.append((0, (1, kap - 1, fa, fb2, nb2, 0, 0, 0, 0, fx)))
            if X == 1 and isb:
                out.append((0, (X, kap, fa, fb2, nb2, 0, run0, au, rows, fx)))
        return out

    @lru_cache(None)
    def V(st):
        X, kap, fa, fb, nb, run, run0, au, rows, fx = st
        if 'fxi' in F and fx and kap == 0: return 0
        v = 0
        for w, t in moves(st):
            if ok(t): v = max(v, w + V(t))
        if fa == 0:
            if 'l45' in F and kap == 1: v = min(v, 2 if fb == 0 else 4)
            if cap is not None:
                c = cap(kap, fb == 0)
                if c is not None: v = min(v, c)
        return v
    return lambda g, h: V((0, 0, g, h, 0, 0, 0, 0, 0, False))

# scenarios of constants_diag/NOTES.md 1.2 (caps at states with no alpha left; second argument: no beta left)
SCEN = {
    'none':   None,
    'stored': lambda k, e: {2: 6, 3: 12}.get(k) if e else None,
    'thm11':  lambda k, e: k*(k + 1) if e and k >= 1 else None,
    'H1':     lambda k, e: 2*k if e and k >= 1 else None,
    'capk':   lambda k, e: k if e and k >= 1 else None,
    'cap0':   lambda k, e: 0 if e and k >= 1 else None,
    'capkF':  lambda k, e: k if k >= 1 else None,
    'cap0F':  lambda k, e: 0 if k >= 1 else None,
}

if __name__ == '__main__':
    # control against the checked program growth13/count13.py on g + h <= 12
    sys.path.insert(0, '../../growth13'); sys.path.insert(0, '../step_two')
    import count13
    tests = [((), None, {}), (ALL, None, {}), (('last',), None, {}), (('last', 'm2', 'l45', 'fxi'), None, {}),
             (('last', 'm2', 'm3', 'l45'), None, {}), (ALL, SCEN['stored'], {(2, True): 6, (3, True): 12}),
             (ALL, lambda k, e: {1: 3, 2: 5}.get(k) if not e else None, {(1, False): 3, (2, False): 5})]
    for flags, mine_cap, c13caps in tests:
        f = make(flags, mine_cap); r = count13.make(flags, caps=c13caps or None)
        bad = [(g, h, f(g, h), r(g, h)) for g in range(1, 12) for h in range(1, 12) if g + h <= 12 and f(g, h) != r(g, h)]
        print('flags', flags, 'caps', c13caps, 'pairs g+h<=12 differing from count13:', bad)
    f = make(ALL, SCEN['stored'])
    print('stored: N(2,2..5) =', [f(2, h) for h in range(2, 6)], 'N(3,2), N(3,3), N(4,2) =', f(3, 2), f(3, 3), f(4, 2))
