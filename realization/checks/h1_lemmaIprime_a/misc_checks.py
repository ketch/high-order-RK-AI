"""misc_checks.py: (1) levels of check B's examples modulo 41, 53, 59 (compare h1_lemmaIprime/NOTES.md Section 2 table);
(2) gap b = 1 spaces t^d P_m are never killable (used in my remark that Theorem 11 does not need "no monomial");
(3) monomial spaces with gap 2 and x >= 3, and Lemma 2 (i) with monomials (negative control: dim L_0 = b occurs)."""
import sys, os, ast
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
from itertools import combinations
ex = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h1_b', 'ex')
print('(1) levels of check B examples')
for fn in sorted(os.listdir(ex)):
    S = Space(ast.literal_eval(open(os.path.join(ex, fn)).read()))
    out = []
    for p in (41, 53, 59, 61):
        try: ms = ModSpace(S, p)
        except ZeroDivisionError: out.append((p, 'bad')); continue
        if not ms.good: out.append((p, 'bad')); continue
        cl, lev = ms.closure(); out.append((p, lev))
    print('  %-28s x=%d b=%d m=%d levels %s' % (fn, S.x, S.b, S.m, out))
print('(2) b = 1: W = t^d P_m')
for d in range(1, 4):
    for mm in range(0, 4):
        S = Space([[1 if a == d + j else 0 for a in range(1, d + mm + 2)] for j in range(mm + 1)])
        ms = ModSpace(S, 41); cl, lev = ms.closure()
        print('  d=%d m=%d x=%d b=%d closure %d of %d' % (d, mm, S.x, S.b, cl.shape[1], S.m))
print('(3) monomial spaces t^e, e in a subset of {1..7}, 2 <= x: killable ones, and max dim L_c vs b')
cnt = 0; kil = []; lb = 0
for x in range(2, 6):
    for ex_ in combinations(range(1, 8), x):
        S = Space([[1 if a == e else 0 for a in range(1, 9)] for e in ex_])
        ms = ModSpace(S, 41); cl, lev = ms.closure(); cnt += 1
        mL = max(ms.L(c).shape[1] for c in range(41))
        if mL >= S.b: lb += 1
        if cl.shape[1] == S.m: kil.append((ex_, S.x, S.b))
print('  %d spaces; killable: %s; spaces with some dim L_c >= b: %d' % (cnt, kil, lb))
print('  check x <= b(b-1) for the killable ones:', all(x <= b * (b - 1) for _, x, b in kil))
