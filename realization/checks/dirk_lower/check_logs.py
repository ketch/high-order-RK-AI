"""Checks the Singular logs: no error message, every case finished, solutions exactly where expected, and every solution satisfies the equations that later runs use as known.   python3 check_logs.py LOGDIR"""
import sys, os, re
from sympy import sympify, groebner, symbols
from groebner import CASES
D = sys.argv[1]; names = list(CASES) + ['meet_%s_%d' % (f, c) for f in ('S1a', 'S1b', 'S2') for c in (0, 1)] + ['indep_' + f for f in ('S1a', 'S1b', 'S2')] + ['control_S1a_1', 'control_S1b_1']; tot = 0
some = {'O6_case1_rows3', 'O7_case1_rows3', 'N5_case1_rows3', 'N6_case1_rows3', 'O6_case1_rows4', 'O7_case1_rows4', 'N5_case1_rows4', 'N6_case1_rows4', 'Di_O_11', 'Di_N_11', 'C4_O_11', 'control_S1a_1'}
for n in names:
    t = [l for l in open(os.path.join(D, n + '.log')) if 'redefining' not in l]; assert not any(l.lstrip().startswith('?') or 'rror' in l for l in t), n
    m = re.match(r'RESULT (\S+): systems (\d+) with solutions (\d+)', t[-1]); assert m and m.group(1) == n; tot += int(m.group(2)); assert (int(m.group(3)) > 0) == (n in some), (n, t[-1])
    if n[1:].startswith(('6_case1_rows', '7_case1_rows', '5_case1_rows')):
        tag = None
        for l in t[:-1]:
            if l.startswith('SOLUTIONS'): tag = l; continue
            I = [sympify(x) for x in l.strip().split(',')]; xi = 0 if 'xi=0' in tag else 1; s = re.search(r' th=(\d+)', tag); V = sorted(set().union(*[x.free_symbols for x in I]) | set(symbols('bBA bCA bCB bDA bDB bDC kB kC kD lC lD aCB aDC')), key=str)
            if s: I.append(sympify('bBA-' + s.group(1)))
            G = groebner(I, *V, order='lex'); has = lambda *q: all(G.contains(sympify(x)) for x in q); assert has('kC', f'lC-{xi}', 'bCA', 'bCB-bBA-1', 'aCB-1' if n.endswith('3') else '0'), (n, l)
            if n.endswith('4'):
                th = (4 if n[0] == 'O' else 3)
                if has(f'bBA-{th}'): assert n[1] in '65' and n[:2] != 'N6' and n[:2] != 'O7', (n, l)                    # S1, only for K = 6
                else: assert has('bBA+2', 'kD', 'lD-1', 'bDA', 'bDB', 'bDC-bBA-2', 'aDC-1') and xi == 1, (n, l)       # S2
        print(n, 'solutions as expected')
print(len(names), 'runs,', tot, 'systems; all as expected')
