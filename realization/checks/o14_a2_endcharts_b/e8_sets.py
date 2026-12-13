"""List of finite base-point sets for e8_exactpts.py -> exact_sets.json"""
import json
import sympy as sp
from a2lib import EXC
def lines(fn, tag):
    return [l[len(tag) + 2:].strip() for l in open(fn) if l.startswith('@' + tag + ' ')]
sets = []
for i in range(4, 10):
    cond = str(EXC[i]['cond'])
    for flag in ('F2', 'F4'):
        fn = 'sing/dec%d_%s.out' % (i, flag)
        for k, x in enumerate(lines(fn, 'TAILFAC' if flag == 'F2' else 'CONSFAC')):
            sets.append({'name': 'ex%d_%s_c%d' % (i, flag, k + 1), 'chart': i, 'flag': flag, 'ideal': [cond, x.split(' :: ')[1]], 'mode': 'flag'})
        for k, x in enumerate(lines(fn, 'PENCFAC')):
            poly = x.split(' :: ')[1]
            if poly.strip() != '1':
                sets.append({'name': 'ex%d_%s_p%d' % (i, flag, k + 1), 'chart': i, 'flag': flag, 'ideal': [cond, poly], 'mode': 'pencil'})
cub = lines('sing/dec2_F2.out', 'PENCPT')[0].split(' ', 1)[1].split(',')
sets.append({'name': 'or2_F2_pcub', 'chart': 2, 'flag': 'F2', 'ideal': cub, 'mode': 'pencil'})
sets.append({'name': 'or2_F4_p', 'chart': 2, 'flag': 'F4', 'ideal': ['b-1', '6*a^2-15*a+10'], 'mode': 'pencil'})
c3 = [('6*b^2-15*b+10', 'a-b'), ('b-2', '2*a-3'), ('2*b-1', '18*a^3-39*a^2+25*a-3'), ('3*b^2-7*b+5', '3*a+b-5')]
for k, x in enumerate(c3):
    sets.append({'name': 'or3_F4_p%d' % (k + 1), 'chart': 3, 'flag': 'F4', 'ideal': list(x), 'mode': 'pencil'})
pp = [x.split(' ', 1)[1].split(',') for x in lines('sing/dec3_F2.out', 'PENCPT')]
for k, x in enumerate(pp):
    if sp.degree(sp.sympify(x[0].replace('^', '**')), sp.Symbol('b')) >= 2:
        sets.append({'name': 'or3_F2_p%d' % (k + 1), 'chart': 3, 'flag': 'F2', 'ideal': x, 'mode': 'pencil'})
for k, x in enumerate(c3):
    sets.append({'name': 'or3_F2_z%d' % (k + 1), 'chart': 3, 'flag': 'F2', 'ideal': list(x), 'mode': 'flag'})
json.dump(sets, open('exact_sets.json', 'w'), indent=0)
print(len(sets), [s['name'] for s in sets])
