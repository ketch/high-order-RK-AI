"""Point-set specs for points_run.jl: exceptional charts 4-9 (all components are finite sets of b over the chart
field) and the isolated base points of the ordinary charts (from sing/dec*.out and sing/f2zero*.out)."""
import json, re
import sympy as sp
from e2_json import terms
from a2lib import EXC
a, b = sp.symbols('a b')
P = lambda s: sp.sympify(s.replace('^', '**'))


def lines(fn, tag):
    out = []
    for line in open(fn):
        if line.startswith('@' + tag + ' '):
            out.append(line[len(tag) + 2:].strip())
    return out


specs = []
for i in range(4, 10):
    cond = EXC[i]['cond']
    for flag in ('F2', 'F4'):
        sets = []
        fn = 'sing/dec%d_%s.out' % (i, flag)
        tag = 'TAILFAC' if flag == 'F2' else 'CONSFAC'
        for x in lines(fn, tag):
            mult, poly = x.split(' :: ')
            sets.append({'label': '%s %s' % (tag, poly[:40]), 'tri': [terms(cond), terms(P(poly))], 'mode': 'flag'})
        for x in lines(fn, 'PENCFAC'):
            mult, poly = x.split(' :: ')
            if P(poly).free_symbols:
                sets.append({'label': 'PENCFAC %s' % poly[:40], 'tri': [terms(cond), terms(P(poly))], 'mode': 'pencil'})
        specs.append({'name': 'exc_chart%d_%s' % (i, flag), 'datadir': 'data', 'chart': i, 'flag': flag, 'sets': sets})

# ordinary isolated sets (non-guard); order "ba": first polynomial in b, second in (a,b)
def pt(label, pb, pab, mode):
    return {'label': label, 'tri': [terms(P(pb)), terms(P(pab))], 'mode': mode, 'order': 'ba'}

dec2F2 = lines('sing/dec2_F2.out', 'PENCPT')
cub = dec2F2[0].split(' ', 1)[1].split(',')
specs.append({'name': 'pts_chart2_F2', 'datadir': 'data', 'chart': 2, 'flag': 'F2',
              'sets': [pt('pencil cubic set', cub[0], cub[1], 'pencil')]})
specs.append({'name': 'pts_chart2_F4', 'datadir': 'data', 'chart': 2, 'flag': 'F4',
              'sets': [pt('pencil (b=1, 6a^2-15a+10)', 'b-1', '6*a^2-15*a+10', 'pencil')]})
c3 = [('6*b^2-15*b+10', 'a-b'), ('b-2', '2*a-3'), ('2*b-1', '18*a^3-39*a^2+25*a-3'), ('3*b^2-7*b+5', '3*a+b-5')]
specs.append({'name': 'pts_chart3_F4', 'datadir': 'data', 'chart': 3, 'flag': 'F4',
              'sets': [pt('pencil ' + x[0], x[0], x[1], 'pencil') for x in c3]})
# chart 3 F2 (the remaining chart): isolated pencil bases of degrees 2, 10, 3 and the non-pencil zeros of pair 0
pp = [x.split(' ', 1)[1].split(',') for x in lines('sing/dec3_F2.out', 'PENCPT')]
pp = [x for x in pp if sp.degree(P(x[0]), b) >= 2]
specs.append({'name': 'pts_chart3_F2', 'datadir': 'data', 'chart': 3, 'flag': 'F2',
              'sets': [pt('pencil base degree %d' % sp.degree(P(x[0]), b), x[0], x[1], 'pencil') for x in pp] +
                      [pt('pair-0 zero ' + x[0], x[0], x[1], 'flag') for x in c3]})
for s in specs:
    json.dump(s, open('specs/%s.json' % s['name'], 'w'))
    print(s['name'], [x['label'][:30] + ' ' + x['mode'] for x in s['sets']])
