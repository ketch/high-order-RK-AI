"""Summarize sing/dec*.out (exact decompositions) and write curve specs for the Julia driver:
specs/{chart}_{flag}_{name}.json with fields name, fstar (5 term lists), curve (term list), swap.
"""
import os, re, json, sys
import sympy as sp
from e2_json import terms

a, b = sp.symbols('a b')


def P(s):
    return sp.sympify(s.replace('^', '**'))


def bideg(e):
    e = sp.expand(e)
    if e == 0:
        return (-1, -1)
    Pp = sp.Poly(e, a, b)
    return (Pp.degree(a), Pp.degree(b))


def parse(fn):
    out = {'lines': []}
    for line in open(fn):
        if line.startswith('@'):
            out['lines'].append(line[1:].rstrip('\n'))
    return out


def main():
    os.makedirs('specs', exist_ok=True)
    for fn in sorted(os.listdir('sing')):
        m = re.match(r'dec(\d)_(F\d)\.out$', fn)
        if not m:
            continue
        i, flag = int(m.group(1)), m.group(2)
        L = parse('sing/' + fn)['lines']
        print('=== chart %d %s' % (i, flag))
        fstar = {}
        curves = {}
        for line in L:
            tag, rest = line.split(' ', 1)
            if tag in ('TAILFAC', 'CONSFAC', 'G0FAC', 'PENCFAC'):
                mult, poly = rest.split(' :: ')
                print('  %-8s mult %s  bidegree %s  %s' % (tag, mult, bideg(P(poly)), poly if len(poly) < 90 else poly[:90] + '...'))
                if tag in ('TAILFAC', 'CONSFAC'):
                    curves.setdefault(tag, []).append(poly)
            elif tag == 'FSTAR':
                j, poly = rest.split(' ', 1)
                fstar[(0, int(j))] = poly
            elif tag == 'CURVE':
                parts = rest.split(' ')
                cm = int(parts[0])
                if parts[1] == 'FSTAR':
                    fstar[(cm, int(parts[2]))] = ' '.join(parts[3:])
                elif parts[1] == 'PAIR':
                    print('  curve %d: pair %s, content %s' % (cm, parts[2], ' '.join(parts[4:])[:80]))
                else:
                    print('  curve %d: %s' % (cm, rest[:100]))
            elif tag in ('CONS', 'G0', 'FCONTENT', 'PENCGCD'):
                print('  %-8s %s' % (tag, rest if len(rest) < 100 else rest[:100] + '...'))
            else:
                print('  %-8s %s' % (tag, rest if len(rest) < 160 else rest[:160] + '...'))
        if i >= 4:
            continue
        # specs (ordinary charts only)
        if (0, 1) in fstar:
            fs = [terms(fstar[(0, j)]) for j in range(1, 6)]
            print('  shape degrees', [bideg(P(fstar[(0, j)])) for j in range(1, 6)])
            for k, cpoly in enumerate(curves.get('TAILFAC', [])):
                json.dump({'name': 'chart%d_%s_tail%d' % (i, flag, k + 1), 'fstar': fs, 'curve': terms(cpoly),
                           'swap': bideg(P(cpoly))[1] == 0},
                          open('specs/chart%d_%s_tail%d.json' % (i, flag, k + 1), 'w'))
        for k, cpoly in enumerate(curves.get('CONSFAC', [])):
            if (k + 1, 1) in fstar:
                fs = [terms(fstar[(k + 1, j)]) for j in range(1, 6)]
                json.dump({'name': 'chart%d_%s_cons%d' % (i, flag, k + 1), 'fstar': fs, 'curve': terms(cpoly),
                           'swap': bideg(P(cpoly))[1] == 0},
                          open('specs/chart%d_%s_cons%d.json' % (i, flag, k + 1), 'w'))


if __name__ == '__main__':
    main()
