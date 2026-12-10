"""compare.py: own13.py against ../../growth13/count13.py (the program under check) and ../step_two/count_own.py (checked),
for all pairs 2 <= g, h <= 10 with g + h <= 12 (the pairs that bounds13.py takes from count13), with all six rules and with none,
and for each rule alone and each rule left out.   python3 -B compare.py"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent.parent/'growth13')); sys.path.insert(0, str(HERE.parent/'step_two'))
import own13, count13, count_own
P = [(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12]
def cmp(name, f, g_):
    bad = [(gh, f(*gh), g_(*gh)) for gh in P if f(*gh) != g_(*gh)]
    print('%-46s %s' % (name, 'equal at all %d pairs' % len(P) if not bad else 'DIFFERENT: %s' % bad))
cmp('all six rules: own13 vs count13(ALL)', own13.solver(), count13.make(count13.ALL))
cmp('no new rule: own13 vs count13()', own13.solver(()), count13.make())
cmp('no new rule: own13 vs count_own.better', own13.solver(()), count_own.better)
for r in own13.RULES:
    cmp('only %s: own13 vs count13' % r, own13.solver((r,)), count13.make((r,)))
    rest = tuple(x for x in own13.RULES if x != r)
    cmp('without %s: own13 vs count13' % r, own13.solver(rest), count13.make(rest))
f = count13.make(count13.ALL)
print('count13 (ALL) table used by bounds13.py:')
for g in range(2, 11): print('  g = %2d:' % g, ' '.join('%3d' % f(g, h) for h in range(2, 11) if g + h <= 12))
# count13.py has a hidden default of at most 99 rows while X = 0 (rows.get(..., 99) in allowed()). own13.py has none.
print('own13 (no 99-row default) without new rules vs count_own.strong (checked, [CS2]):')
cmp('  no new rule: own13 vs count_own.strong', own13.solver(()), count_own.strong)
cmp('  all six rules: own13 vs count13(ALL)', own13.solver(), count13.make(count13.ALL))
fix = count13.make(count13.ALL, rows={(a, b): 10**9 for a in range(0, 12) for b in range(0, 12) if (a, b) not in ((2, 2), (2, 3))})
cmp('  all six rules: own13 vs count13(ALL, 99 removed)', own13.solver(), fix)
