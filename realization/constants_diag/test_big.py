"""test_big.py: count_big.make must equal ../growth13/count13.make for all 2 <= g, h, g + h <= 12, under several rule sets."""
import sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/'growth13')); sys.path.insert(0, str(HERE))
import count13, count_big
P = [(g, h) for g in range(1, 12) for h in range(1, 12) if g + h <= 12]
sets = [('no rules', dict(flags=())), ('ALL', dict(flags=count13.ALL)),
        ('ALL + caps kappa(kappa+1), kappa 2..11', dict(flags=count13.ALL, caps={(k, True): k*(k+1) for k in range(2, 12)})),
        ('ALL + H1 caps 2 kappa', dict(flags=count13.ALL, caps={(k, True): 2*k for k in range(2, 12)})),
        ('ALL + caps kappa', dict(flags=count13.ALL, caps={(k, True): k for k in range(1, 12)})),
        ('ALL + caps (kappa, False)', dict(flags=count13.ALL, caps={(2, False): 6, (3, False): 5})),
        ('ALL + rows r24_13', dict(flags=count13.ALL, rows={(2, 4): 13})),
        ('ALL + rows r3any_9', dict(flags=count13.ALL, rows={(3, h): 9 for h in range(0, 10)})),
        ('last,m2,l45,fxi', dict(flags=('last', 'm2', 'l45', 'fxi')))]
for name, kw in sets:
    t0 = time.time(); a = count13.make(**kw); b = count_big.make(**kw)
    bad = [(g, h, a(g, h), b(g, h)) for g, h in P if a(g, h) != b(g, h)]
    print('%-42s equal on %d pairs: %s  (%.1f s)' % (name, len(P), not bad, time.time() - t0), bad[:5])
# capfn form = caps dict form
kw = dict(flags=count13.ALL, caps={(k, True): k*(k+1) for k in range(1, 12)}); a = count13.make(**kw); b = count_big.make(flags=count13.ALL, capfn=lambda k: k*(k+1))
print('capfn kappa(kappa+1) = caps dict (kappa 1..11):', all(a(g, h) == b(g, h) for g, h in P))
t = count_big.make(trace=True)
for gh in [(2, 4), (3, 3), (3, 2), (4, 2)]: print('worst sequence', gh, t(*gh))
