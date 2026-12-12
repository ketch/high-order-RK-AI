"""Input formats and fail-fast behavior of spancheck.py (command line; exit status 0 = all hold, 1 = a failure,
2 = an error). Writes its temporary inputs to a fresh scratch folder given as the first argument.
usage: python3 test_formats.py SCRATCH_DIR"""
import os
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.dirname(HERE)
sys.path.insert(0, TOOL)
from tabio import read_tableau, parse_rational  # noqa: E402

D = sys.argv[1]
os.makedirs(D, exist_ok=False)
ROOT = os.path.abspath(os.path.join(TOOL, *(['..'] * 4)))


def w(name, text):
    p = os.path.join(D, name)
    with open(p, 'x') as f:
        f.write(text)
    return p


def run(args, want, label, must=None):
    r = subprocess.run([sys.executable, os.path.join(TOOL, 'spancheck.py')] + args, capture_output=True, text=True)
    out = r.stdout + r.stderr
    ok = r.returncode == want and (must is None or must in out)
    last = [ln for ln in out.splitlines() if ln.startswith('[') or ln.startswith('error') or ln.startswith('warning')]
    print('%-62s exit %d (want %d) %s | %s' % (label, r.returncode, want, 'OK' if ok else 'WRONG',
                                              ' / '.join(x[:150] for x in last)))
    return ok


allok = True
# exact parsing
for tok, val in [('0.1', Fraction(1, 10)), ('1.5e-3', Fraction(3, 2000)), ('-7/21', Fraction(-1, 3)), ('2', 2),
                 ('1E2', 100), ('.5', Fraction(1, 2))]:
    ok = parse_rational(tok) == val
    allok &= ok
    print('parse %-8s -> %-8s %s' % (tok, parse_rational(tok), 'OK' if ok else 'WRONG'))

rk4_rkjit = '# RK4 in the rkjit layout (strict lower A row by row, then b)\n1/2\n0\n0.5\n0\n0\n1\n1/6\n1/3\n1/3\n1/6\n'
allok &= run([w('rk4_rkjit.txt', rk4_rkjit), '4'], 0, 'rkjit layout, RK4, P=4')
allok &= run([os.path.join(D, 'rk4_rkjit.txt'), '5'], 1, 'rkjit layout, RK4, P=5 (fails at 5)', 'order 5')
allok &= run([w('rkjit_bad.txt', '1\n2\n3\n4\n'), '2'], 2, 'rkjit layout with 4 numbers (not s(s+1)/2)')
allok &= run([w('dup.txt', 'a 2 1 1/2\na 2 1 1/2\nb 1 1\n'), '2'], 2, 'duplicate entry', 'duplicate')
allok &= run([w('badline.txt', 'a 2 1 1/2\nc 1 0\nb 1 1\n'), '2'], 2, 'unknown line', 'unexpected line')
allok &= run([w('badnum.txt', 'a 2 1 1/2x\nb 1 1\n'), '2'], 2, 'malformed number')
allok &= run([w('idx0.txt', 'a 0 1 1\nb 1 1\n'), '2'], 2, 'index 0')
allok &= run([w('twovals.txt', 'a 2 1 1 2\nb 1 1\n'), '2'], 2, 'two values without field line')
rk4 = 'a 2 1 1/2\na 3 2 1/2\na 4 3 1\nb 1 1/6\nb 2 1/3\nb 3 1/3\nb 4 1/6\n'
p = w('rk4.txt', rk4)
allok &= run([p, '4', '3'], 2, 'prime 3 <= P = 4', 'must exceed')
allok &= run([p, '4', '1000001'], 2, 'composite modulus 1000001 = 101 * 9901', 'not prime')
allok &= run([p, '4', '1000003'], 0, 'RK4 modulo 1000003', '[M]')
allok &= run([p, '4', '--perturb', '4', '3', '1/1000'], 1, 'RK4 with a_43 += 1/1000 (c_4 changes: fails at 2)', 'order 2')
allok &= run([w('rk4_dec.txt', rk4.replace('1/6', '0.1666666666666666666667')), '4'], 1,
             'RK4 with b_1 = b_4 = 0.1666666666666666666667 (decimal)', 'warning')
# number fields
allok &= run([w('nf_noroot1.txt', 'field -3 0 1\nroot 2 3\nb 1 1\n'), '1'], 2, 'root interval without a root',
             'contains 0 roots')
allok &= run([w('nf_tworoots.txt', 'field -3 0 1\nroot -2 2\nb 1 1\n'), '1'], 2, 'root interval with two roots',
             'contains 2 roots')
allok &= run([w('nf_nonsqf.txt', 'field 9 0 -6 0 1\nroot 1 2\nb 1 1/2 0 0 0\nb 2 1/2\n'), '1'], 0,
             'm = (x^2-3)^2 (not squarefree)', 'squarefree')
allok &= run([w('var_nonmonic.txt', 'var x 2*x^2 - 6\nb 1 1\n'), '1'], 2, 'var relation not monic', 'monic')
allok &= run([w('var_mixed.txt', 'var x x^2 - 3\nfield -3 0 1\nb 1 1\n'), '1'], 2, 'field and var mixed')
allok &= run([w('var_one.txt', '# Gauss 2 with x = sqrt 3 in the var layout\nvar x x^2 - 3\nroot 1.7 1.8\n'
                'a 1 1 1/4\na 1 2 1/4 - x/6\na 2 1 1/4 + x/6\na 2 2 1/4\nb 1 1/2\nb 2 1/2\n'), '4'], 0,
             'one var line = field line (Gauss 2, order 4)')
allok &= run([os.path.join(D, 'var_one.txt'), '5'], 1, 'Gauss 2, P = 5', 'order 5')
allok &= run([os.path.join(D, 'var_one.txt'), '5', 'auto'], 1, 'Gauss 2 modulo an automatic prime', '[M]')
allok &= run([os.path.join(D, 'var_one.txt'), '4', '1000003'], 2, 'x^2 - 3 has no root mod 1000003?', 'no root') \
    if pow(3, (1000003 - 1) // 2, 1000003) != 1 else True
allok &= run([os.path.join(ROOT, 'realization/checks/tools/spancheck/tests/inputs/zerodivisor_tower.txt'), '2'], 2,
             'tower that is not a field (zero divisor met)', 'zero divisor')
# float tableau from a search: exact check of the decimal numbers as written (fails early, with a warning)
sol = os.path.join(ROOT, 'search/solutions/s13_p9_reducedgeo_seed913_1634.txt')
if os.path.exists(sol):
    allok &= run([sol, '9'], 1, 'float64 tableau (rkjit layout) from search/solutions', 'warning')
print('all as expected:', allok)
sys.exit(0 if allok else 1)
