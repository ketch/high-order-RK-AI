"""Convert Moenius's explicit 13-stage method of order 9 (exact data: data/moenius13_order9_tower.json, the file
results/sigma_rur_inner1_tower.json of the ancillary data of Zenodo doi:10.5281/zenodo.23874041; read only; the
project's own exact check is verify_moenius13.py at the repository root) to the tower layout of spancheck.py.

Ring: R = Q[t, y] / (F(t), y^2 - P1(t) y - P0(t)), deg F = 8 (integer coefficients, not monic: divided by its
leading coefficient here), P0, P1 of degree <= 7 with rational coefficients. Free coordinates are u(t) + v(t) y
(field 'uv', coefficient lists, constant first); fixed coordinates are rationals (field 'system'/'fixed'); every
other entry of the strictly lower triangle is zero (free + fixed must cover all 78 + 13 coordinates).
usage: python3 moenius_tower.py OUTFILE   (refuses to overwrite)
"""
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from tabio import poly_str  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, *(['..'] * 5)))
SRC = os.path.join(ROOT, 'data/moenius13_order9_tower.json')
NAMES = ['t', 'y']


def main(out):
    d = json.load(open(SRC))
    sysd, tw = d['system'], d['tower']
    s = sysd['s']
    Fc = [F(x) for x in tw['F']]
    lead = Fc[-1]
    mt = {(i, 0): c / lead for i, c in enumerate(Fc) if c}
    my = {(0, 2): F(1)}
    for i, c in enumerate(tw['P1']):
        if F(c):
            my[(i, 1)] = -F(c)
    for i, c in enumerate(tw['P0']):
        if F(c):
            my[(i, 0)] = -F(c)
    ent = {}
    for key, val in sysd['fixed'].items():
        ent[key] = {(0, 0): F(val)} if F(val) else {}
    for key in sysd['free']:
        u, v = tw['uv'][key]
        pd = {}
        for i, c in enumerate(u):
            if F(c):
                pd[(i, 0)] = F(c)
        for i, c in enumerate(v):
            if F(c):
                pd[(i, 1)] = F(c)
        ent[key] = pd
    want = ['a%d,%d' % (i, j) for i in range(2, s + 1) for j in range(1, i)] + ['b%d' % i for i in range(1, s + 1)]
    missing = [k for k in want if k not in ent]
    extra = [k for k in ent if k not in want]
    if extra:
        raise SystemExit('error: unexpected coordinates %s' % extra)
    print('coordinates: %d given (%d fixed, %d free); %d not given (zero): %s' % (
        len(ent), len(sysd['fixed']), len(sysd['free']), len(missing), missing))
    with open(out, 'x') as f:
        f.write("# Moenius's explicit 13-stage method of order 9, exact. Transcribed by realization/checks/tools/"
                "spancheck/convert/moenius_tower.py\n# from data/moenius13_order9_tower.json (Zenodo "
                "doi:10.5281/zenodo.23874041, results/sigma_rur_inner1_tower.json).\n")
        f.write('# R = Q[t, y]/(F(t), y^2 - P1(t) y - P0(t)); F divided by its leading coefficient %s\n' % lead)
        f.write('# coordinates not given in the file (zero): %s\n' % ' '.join(missing))
        f.write('var t %s\n' % poly_str(mt, NAMES))
        f.write('var y %s\n' % poly_str(my, NAMES))
        for i in range(2, s + 1):
            for j in range(1, i):
                pd = ent.get('a%d,%d' % (i, j), {})
                if pd:
                    f.write('a %d %d %s\n' % (i, j, poly_str(pd, NAMES)))
        for i in range(1, s + 1):
            pd = ent.get('b%d' % i, {})
            if pd:
                f.write('b %d %s\n' % (i, poly_str(pd, NAMES)))
    print('written', out)


if __name__ == '__main__':
    main(sys.argv[1])
