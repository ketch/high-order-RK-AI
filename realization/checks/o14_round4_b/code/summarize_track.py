"""Summarize the numerical log-derivative orders of the cuts on the 40 moving sheets near w = 0.

Usage: python3 summarize_track.py trk_1e-K.txt [more files, smallest |w| last]
For each file prints, per sheet, the limit cluster (by the h-normalized f, g) and Re(w v'/v) for
Q~, I_L~, I_R~, then the sums over sheets of min(ord Q~, ord I_R~) and min(ord I_L~, ord I_R~) after
rounding each log-derivative to the nearest multiple of 1/4 (the ramification indices in round4.md are
1, 2, 4).  The rounding distance is reported so that unconverged values are visible.
"""
import sys
from fractions import Fraction


def parse(fn):
    rows = []
    for line in open(fn):
        if line.startswith('#'):
            continue
        s = line.rstrip('\n').split('\t')
        k = int(s[0])
        f = [complex(x.replace('im', 'j').replace(' ', '')) for x in s[1:6]]
        g = [complex(x.replace('im', 'j').replace(' ', '')) for x in s[6:11]]
        lg = [float(x) for x in s[11:14]]
        ld = [float(x) for x in s[14:17]]
        rows.append(dict(k=k, f=f, g=g, lg=lg, ld=ld, im=float(s[17]), res=float(s[18])))
    return rows


# Limits at w=0 from cgpt/order14-24/round4.log (h-normalized f(0), first coordinate of g(0)),
# and the table of round4.md: row -> (e, d, q, l, r) lower bounds in t-units.
# Rows sharing a limit point are merged: 11+13, 14+17, 15+18.  Row 5 has an algebraic g(0).
LIMITS = [  # (label, f(0), g1(0))
    ('0', (-1/2144, 0, 0, 0, 165/2144), -1/222),
    ('1', (5/111, 106/333, 0, 0, 0), -1/317),
    ('2', (-1/1154, 0, 0, 165/1154, 0), -3/766),
    ('3', (0, -1/1427, 0, 0, 110/1427), -3/356),
    ('4', (1, 0, 0, 0, 0), -1/307),
    ('5', (1, 0, 0, 0, 0), -0.003041),   # algebraic g(0); value read off our numerics at w=1e-4
    ('6', (0, 1/3, 0, 0, 0), -1/317),
    ('7', (0, 1/3, 0, 0, 0), -1/272),
    ('8', (0, 1/3, 0, 0, 0), -1/263),
    ('9', (0, 0, -1/4, 0, 0), -4/619),
    ('10', (0, 0, -1/4, 0, 0), -1/281),
    ('11+13', (0, 0, 0, 1/7, 0), -1/180),
    ('12', (0, 0, 0, 1/7, 0), -10/2269),
    ('14+17', (0, 0, 0, 0, 1/13), -1/67),
    ('15+18', (0, 0, 0, 0, 1/13), 5/38),
    ('16', (0, 0, 0, 0, 1/13), -5/708),
]
TABLE = {0: (1, 1, 0, 0, 0), 1: (1, 1, 1, 0, 0), 2: (1, 1, 0, 0, 0), 3: (1, 2, 1, 0, 0), 4: (1, 1, 0, 12, 23),
         5: (1, 2, 0, 6, 14), 6: (1, 1, 4, 42, 24), 7: (1, 2, 2, 16, 24), 8: (1, 2, 2, 10, 24), 9: (1, 3, 4, 19, 24),
         10: (1, 5, 6, 34, 24), 11: (2, 2, 22, 48, 48), 12: (1, 2, 6, 26, 44), 13: (1, 4, 9, 27, 24),
         14: (1, 1, 4, 25, 24), 15: (1, 2, 14, 24, 24), 16: (2, 2, 16, 72, 108), 17: (1, 2, 10, 48, 48),
         18: (4, 4, 48, 121, 120)}


def cluster(r):
    f, g = r['f'], r['g']
    best = None
    for lab, f0, g1 in LIMITS:
        df = max(abs(a - b) for a, b in zip(f, f0))
        dg = abs(g[0] - g1) if g1 is not None else 0.002
        d = df + 10 * dg
        if best is None or d < best[0]:
            best = (d, lab)
    return best[1]


def q4(x):
    return Fraction(round(4 * x), 4)


for fn in sys.argv[1:]:
    rows = parse(fn)
    print('==', fn, '; sheets', len(rows))
    smix = sreg = sq = sl = sr = 0
    worst = 0
    for r in sorted(rows, key=cluster):
        o = [q4(x) for x in r['ld']]
        worst = max(worst, max(abs(x - float(y)) for x, y in zip(r['ld'], o)))
        smix += min(o[0], o[2]); sreg += min(o[1], o[2])
        sq += o[0]; sl += o[1]; sr += o[2]
        print('%3d %-22s ldQ %10.5f ldIL %10.5f ldIR %10.5f |Im| %.1e' % (r['k'], cluster(r), *r['ld'], r['im']))
    print('rounded to quarters: sum ord Q~ = %s, sum ord I_L~ = %s, sum ord I_R~ = %s' % (sq, sl, sr))
    print('sum min(Q~, I_R~) = %s (claim 240); sum min(I_L~, I_R~) = %s (claim 833); max distance to the quarter grid %.4f'
          % (smix, sreg, worst))
    # per-row comparison with the table (w-units: t-order / e; merged rows compared as sorted lists)
    groups = {}
    for r in rows:
        groups.setdefault(cluster(r), []).append(r)
    for lab, _, _ in LIMITS:
        rs = groups.get(lab, [])
        ids = [int(x) for x in lab.split('+')]
        exp = []
        for i in ids:
            e, d, q, l, rr = TABLE[i]
            exp += [(Fraction(q, e), Fraction(l, e), Fraction(rr, e))] * d
        got = sorted([tuple(q4(x) for x in r['ld']) for r in rs])
        print('row %-6s sheets %d (table %d): numerical orders (Q~, I_L~, I_R~) %s ; table lower bounds %s'
              % (lab, len(rs), len(exp), [tuple(str(x) for x in t) for t in got], sorted(set(tuple(str(x) for x in t) for t in exp))))
