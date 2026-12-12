"""Command-line tests of the corrections made after checks A and B of the tool (2026-12-12;
realization/checks/spancheck_tool_a/CHECK.md C1-C10, realization/checks/spancheck_tool_b/CHECK.md 1-7).
Exit status: 0 = all conditions hold, 1 = a condition fails, 2 = any error. Writes its inputs to a fresh scratch folder.
usage: python3 test_corrections.py SCRATCH_DIR"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.dirname(HERE)
D = sys.argv[1]
os.makedirs(D, exist_ok=False)


def w(name, text):
    p = os.path.join(D, name)
    with open(p, 'x', encoding='utf-8') as f:
        f.write(text)
    return p


def run(args, want, label, must=None, mustnot=None):
    r = subprocess.run([sys.executable, os.path.join(TOOL, 'spancheck.py')] + args, capture_output=True, text=True)
    out = r.stdout + r.stderr
    ok = (r.returncode == want and (must is None or must in out) and (mustnot is None or mustnot not in out)
          and 'Traceback' not in out)
    last = [ln for ln in out.splitlines() if ln.startswith('[') or ln.startswith('error') or ln.startswith('warning')]
    print('%-66s exit %d (want %d) %s | %s' % (label, r.returncode, want, 'OK' if ok else 'WRONG',
                                              ' / '.join(x[:140] for x in last)))
    return ok


rk4 = 'a 2 1 1/2\na 3 2 1/2\na 4 3 1\nb 1 1/6\nb 2 1/3\nb 3 1/3\nb 4 1/6\n'
sq2 = 'field -2 0 1\nroot 1 2\na 1 1 1 -1/2\na 2 1 0 1/2\na 2 2 1 -1/2\nb 1 0 1/2\nb 2 1 -1/2\n'  # SDIRK2, order 2
tower = 'var u u^2 - 3\nvar v v^2 - 5\nb 1 1\n'
p_rk4, p_sq2, p_tow = w('rk4.txt', rk4), w('sq2.txt', sq2), w('tower.txt', tower)
ok = True
# A-C1, B-2: errors never exit with 1
ok &= run([os.path.join(D, 'missing.txt'), '4'], 2, 'missing file (A-C1, B-2)', 'error')
ok &= run([p_rk4, '4', '--perturb', '9', '9', '1'], 2, '--perturb index > s (A-C1, B-2)', 'indices')
ok &= run([p_rk4, '4', '--perturb', '2', '1'], 2, '--perturb with two arguments (B-2)', 'three arguments')
ok &= run([p_rk4, '4', '--root-mod'], 2, '--root-mod without a value (A-C1)', 'needs a value')
# A-C2: index < 1
ok &= run([p_rk4, '4', '--perturb', '0', '1', '1'], 2, '--perturb 0 1 1 (A-C2)', 'indices')
ok &= run([p_rk4, '4', '--perturb', '-1', '1', '1'], 2, '--perturb -1 1 1 (A-C2)')
ok &= run([p_rk4, '4', '--perturb', '4', '3', '-1/1000'], 1, '--perturb with a negative delta still works', 'order 2')
# A-C4, B-5: --root-mod only for a number field with PRIME
ok &= run([p_rk4, '4', '1000003', '--root-mod', '5'], 2, '--root-mod, rational tableau (A-C4)', 'only to a number-field')
ok &= run([p_sq2, '2', '--root-mod', '5'], 2, '--root-mod without PRIME (A-C4, B-5)', 'needs PRIME')
ok &= run([p_tow, '1', '1000003', '--root-mod', '5'], 2, '--root-mod, tower (A-C4)', 'not to a tower')
ok &= run([p_sq2, '2', '1000033', '--root-mod', '1x'], 2, '--root-mod not an integer')
# A-C3, B-1: value at the root, not at the interval midpoint (sqrt 2 - 1 = 0.41421; midpoint value 0.5)
ok &= run([w('approx.txt', 'field -2 0 1\nroot 1 2\nb 1 0 1\n'), '1'], 1, 'approximate residual at the root (A-C3)',
          'about 4.142e-01')
ok &= run([p_sq2, '3'], 1, 'SDIRK2 at order 3: -2/3 + sqrt2/2 = 4.044e-02 (B-1)', 'about 4.044e-02')
# A-C6: floating-point warning counts significant digits
ok &= run([w('f1.txt', rk4.replace('b 1 1/6', 'b 1 1.2345678901234567e-05')), '1'], 1,
          'float64-like 1.2345678901234567e-05 warns (A-C6)', 'warning: decimal')
ok &= run([w('f2.txt', rk4.replace('b 1 1/6', 'b 1 0.1234567890123456')), '1'], 1,
          'float64-like 0.1234567890123456 warns (A-C6)', 'warning: decimal')
ok &= run([w('f3.txt', rk4.replace('a 2 1 1/2', 'a 2 1 0.5')), '4'], 0, 'short decimal 0.5: no warning',
          mustnot='warning')
# B-3: integers with more than 4300 digits (input and residual)
ok &= run([w('big.txt', rk4 + 'a 5 1 ' + '7' * 4400 + '\n'), '4'], 0, 'input integer of 4400 digits (B-3b)', 'hold')
ok &= run([w('huge.txt', rk4.replace('a 4 3 1', 'a 4 3 1e5000')), '4'], 1, 'residual of 5000 digits (B-3a)',
          '5000 digits')
# B-4: modulo a prime, a root line is not used: warning
ok &= run([p_sq2, '2', 'auto'], 0, 'PRIME with a root line: warning (B-4)', 'root line is not used')
red = w('red.txt', 'field 30 0 -11 0 1\nb 1 1\n')  # m = (x^2-5)(x^2-6); mod 1000000007: 6 is a square, 5 is not
ok &= run([red, '1', '1000000007'], 0, 'PRIME, reducible m, a factor without roots mod P: note (B-4)',
          'not checked at all')
# B-6: zero last coefficient of the field line
ok &= run([w('f0.txt', 'field -2 0 1 0\nb 1 1\n'), '1'], 2, 'field line with md = 0 (B-6)', 'nonzero')
# B-7: underscores and non-ASCII digits
ok &= run([w('us.txt', rk4.replace('a 4 3 1', 'a 4 3 1_0/1_0')), '4'], 2, 'underscore in a number (B-7)')
ok &= run([w('ar.txt', rk4.replace('a 4 3 1', 'a 4 3 ١')), '4'], 2, 'Arabic-Indic digit (B-7)')
ok &= run([w('ari.txt', rk4.replace('a 4 3 1', 'a 4 ٣ 1')), '4'], 2, 'Arabic-Indic digit in an index (B-7)')
ok &= run([w('us_i.txt', rk4.replace('a 4 3 1', 'a 4 0_3 1')), '4'], 2, 'underscore in an index (B-7)')
ok &= run([w('var_ar.txt', 'var u u^2 - ٣\nb 1 1\n'), '1'], 2, 'Arabic-Indic digit in an expression (B-7)')
ok &= run([w('var_us.txt', 'var u u^2 - 1_0\nb 1 1\n'), '1'], 2, 'underscore number in an expression (B-7)')
ok &= run([w('var_name.txt', 'var 2u u^2 - 3\nb 1 1\n'), '1'], 2, 'bad variable name')
ok &= run([p_rk4, '٤'], 2, 'P written with an Arabic-Indic digit (B-7)')
ok &= run([p_rk4, '1_0'], 2, 'P with an underscore (B-7)')
# A-C10: the rkjit layout is named with its count
ok &= run([w('rkjit.txt', '1/2\n0\n1/2\n0\n0\n1\n1/6\n1/3\n1/3\n1/6\n'), '4'], 0, 'rkjit layout: count printed (A-C10)',
          'rkjit (10 numbers = s(s+1)/2 with s = 4)')
print('all as expected:', ok)
sys.exit(0 if ok else 1)
