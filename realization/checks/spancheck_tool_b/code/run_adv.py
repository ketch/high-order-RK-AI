"""Adversarial inputs for the spancheck tool: what should be rejected (exit 2), and edge cases that should be
accepted (exit 0/1). Writes the inputs to ../adv/ (refuses to overwrite a file with different content) and prints
one line per test: expected and actual exit status, and the tool's last line of output."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
TOOL = os.path.abspath(os.path.join(ROOT, '..', 'tools', 'spancheck', 'spancheck.py'))
ADV = os.path.join(ROOT, 'adv')

RK4 = 'a 2 1 1/2\na 3 2 1/2\na 4 3 1\nb 1 1/6\nb 2 1/3\nb 3 1/3\nb 4 1/6\n'
SQ2 = 'field -2 0 1\nroot 1 2\na 1 1 1 -1/2\na 2 1 0 1/2\na 2 2 1 -1/2\nb 1 0 1/2\nb 2 1 -1/2\n'  # SDIRK2, order 2

TESTS = [
    # name, file text (or None = use 'file' given in args), P, extra args, expected exit status
    ('ok_rk4_P4', RK4, 4, [], 0),
    ('ok_rk4_P5', RK4, 5, [], 1),
    ('dup_a_same_value', RK4 + 'a 2 1 1/2\n', 4, [], 2),
    ('dup_a_equal_value_other_spelling', RK4 + 'a 2 1 0.5\n', 4, [], 2),
    ('dup_b', RK4 + 'b 4 1/6\n', 4, [], 2),
    ('dup_explicit_zero', RK4 + 'a 1 2 0\na 1 2 0\n', 4, [], 2),
    ('dup_field_entry', SQ2 + 'b 2 1 -1/2\n', 2, [], 2),
    ('second_field_line', 'field -2 0 1\n' + SQ2, 2, [], 2),
    ('second_root_line', SQ2 + 'root 1 3/2\n', 2, [], 2),
    ('missing_value', RK4 + 'a 4 1\n', 4, [], 2),
    ('extra_value_no_field', RK4.replace('a 4 3 1', 'a 4 3 1 2'), 4, [], 2),
    ('index_zero', RK4 + 'b 0 1\n', 4, [], 2),
    ('index_negative', RK4 + 'a -1 1 1\n', 4, [], 2),
    ('index_fraction', RK4 + 'a 1.5 1 1\n', 4, [], 2),
    ('index_missing', RK4.replace('a 4 3 1', 'a 4 1/3'), 4, [], 2),
    ('uppercase_key', RK4 + 'A 2 1 1/2\n', 4, [], 2),
    ('unknown_key', RK4 + 'c 2 1/2\n', 4, [], 2),
    ('divide_by_zero', RK4.replace('a 4 3 1', 'a 4 3 1/0'), 4, [], 2),
    ('nan', RK4.replace('a 4 3 1', 'a 4 3 nan'), 4, [], 2),
    ('inf', RK4.replace('a 4 3 1', 'a 4 3 inf'), 4, [], 2),
    ('hex', RK4.replace('a 4 3 1', 'a 4 3 0x1'), 4, [], 2),
    ('double_slash', RK4.replace('a 4 3 1', 'a 4 3 1/2/3'), 4, [], 2),
    ('two_dots', RK4.replace('a 4 3 1', 'a 4 3 1.0.0'), 4, [], 2),
    ('underscore_digits', RK4.replace('a 4 3 1', 'a 4 3 1_0/1_0'), 4, [], None),
    ('unicode_digit', RK4.replace('a 4 3 1', 'a 4 3 ١'), 4, [], None),
    ('plus_sign_and_exponent', RK4.replace('a 4 3 1', 'a 4 3 +10e-1'), 4, [], 0),
    ('empty_file', '', 4, [], 2),
    ('comments_only', '# nothing\n# here\n', 4, [], 2),
    ('b_only_zero_A', 'b 1 1\n', 1, [], 0),
    ('b_only_zero_A_P2', 'b 1 1\n', 2, [], 1),
    ('rkjit_wrong_count', '1/2\n0\n1/2\n0\n0\n1\n1/6\n1/3\n1/3\n', 4, [], 2),
    ('rkjit_nonnumber', '1/2\n0\n1/2\n0\n0\nx\n1/6\n1/3\n1/3\n1/6\n', 4, [], 2),
    ('rkjit_rk4', '1/2\n0\n1/2\n0\n0\n1\n1/6\n1/3\n1/3\n1/6\n', 4, [], 0),
    ('mixed_rkjit_and_keyed', RK4 + '1/2\n', 4, [], 2),
    ('field_degree0', 'field 5\na 2 1 1\nb 1 1\n', 1, [], 2),
    ('field_leading_zero', 'field -2 0 1 0\na 2 1 1\nb 1 1\n', 1, [], 2),
    ('field_after_entries', 'b 1 1 1\nfield -2 0 1\n', 1, [], None),
    ('root_without_field', RK4 + 'root 1 2\n', 4, [], 2),
    ('root_lo_gt_hi', SQ2.replace('root 1 2', 'root 2 1'), 2, [], 2),
    ('root_endpoint_is_root', 'field -1 0 1\nroot 1 2\nb 1 1\n', 1, [], 2),
    ('root_interval_degenerate', 'field -1 0 1\nroot 1 1\nb 1 1\n', 1, [], 2),
    ('root_interval_irrational_ok', SQ2, 2, [], 0),
    ('field_missing_coeffs', SQ2 + 'a 3 1\n', 2, [], 2),
    ('var_unknown_symbol', 'var u u^2 - 2\na 2 1 u + w\nb 1 1\n', 1, [], 2),
    ('var_later_symbol', 'var u u^2 - v\nvar v v^2 - 2\nb 1 1\n', 1, [], 2),
    ('var_divide_by_var', 'var u u^2 - 2\na 2 1 1/u\nb 1 1\n', 1, [], 2),
    ('var_unbalanced', 'var u u^2 - 2\na 2 1 (1/2\nb 1 1\n', 1, [], 2),
    ('var_negative_power', 'var u u^2 - 2\na 2 1 u^-1\nb 1 1\n', 1, [], 2),
    ('var_fraction_power', 'var u u^2 - 2\na 2 1 u^(1/2)\nb 1 1\n', 1, [], 2),
    ('var_implicit_mult', 'var u u^2 - 2\na 2 1 2u\nb 1 1\n', 1, [], 2),
    ('var_redefined', 'var u u^2 - 2\nvar u u^2 - 3\nb 1 1\n', 1, [], 2),
    ('var_constant_relation', 'var u 5\nb 1 1\n', 1, [], 2),
    ('var_rel_not_in_own_var', 'var u u^2 - 2\nvar v u^2 - 2\nb 1 1\n', 1, [], 2),
    ('P_zero', RK4, 0, [], 2),
    ('P_negative', RK4, -1, [], 2),
    ('P_not_integer', RK4, '4.5', [], 2),
    ('P_text', RK4, 'four', [], 2),
    ('nonexistent_file', None, 4, ['__FILE__=/nonexistent/x.txt'], 2),
    ('prime_equal_P', RK4, 5, ['5'], 2),
    ('prime_below_P', RK4, 5, ['3'], 2),
    ('prime_just_above_P', RK4, 4, ['5'], 0),
    ('prime_2_P1_euler', 'b 1 1\n', 1, ['2'], 0),
    ('prime_one', RK4, 4, ['1'], 2),
    ('prime_zero', RK4, 4, ['0'], 2),
    ('prime_negative', RK4, 4, ['-7'], 2),
    ('prime_text', RK4, 4, ['seven'], 2),
    ('carmichael_561', RK4, 4, ['561'], 2),
    ('carmichael_41041', RK4, 4, ['41041'], 2),
    ('spsp2_2047', RK4, 4, ['2047'], 2),
    ('spsp_2357_3215031751', RK4, 4, ['3215031751'], 2),
    ('spsp_to_41_3317044064679887385961981', RK4, 4, ['3317044064679887385961981'], 2),
    ('composite_above_bound_M61xM89', RK4, 4, [str((2 ** 61 - 1) * (2 ** 89 - 1))], 2),
    ('prime_above_bound_M89', RK4, 4, [str(2 ** 89 - 1)], 0),
    ('prime_M127', RK4, 4, [str(2 ** 127 - 1)], 0),
    ('prime_not_integral_entry', RK4.replace('a 4 3 1', 'a 4 3 1/1000003'), 4, ['1000003'], 2),
    ('field_no_root_mod_p', SQ2, 2, ['1000003'], 2),
    ('root_mod_not_root', SQ2, 2, ['1000033', '--root-mod', '5'], 2),
    ('root_mod_without_prime', SQ2, 2, ['--root-mod', '5'], 2),
    ('perturb_out_of_range', RK4, 4, ['--perturb', '9', '9', '1'], 2),
    ('perturb_bad_delta', RK4, 4, ['--perturb', '2', '1', 'abc'], 2),
    ('perturb_missing_args', RK4, 4, ['--perturb', '2', '1'], 2),
    ('perturb_zero_delta', RK4, 4, ['--perturb', '2', '1', '0'], 0),
    ('perturb_number_field', SQ2, 2, ['--perturb', '2', '1', '1/1000'], 1),
    ('unknown_option', RK4, 4, ['--foo'], 2),
    ('extra_positional', RK4, 4, ['1000003', '17'], 2),
    ('huge_exponent', RK4.replace('a 4 3 1', 'a 4 3 1e5000'), 4, [], 1),
    ('upper_entry_is_implicit', 'a 1 2 1\nb 2 1\n', 2, [], None),
]


def main():
    os.makedirs(ADV, exist_ok=True)
    nbad = 0
    for name, text, P, args, want in TESTS:
        path = os.path.join(ADV, name + '.txt')
        extra = []
        for a in args:
            if a.startswith('__FILE__='):
                path = a.split('=', 1)[1]
            else:
                extra.append(a)
        if text is not None:
            if os.path.exists(path):
                with open(path) as f:
                    if f.read() != text:
                        raise SystemExit('refusing to overwrite ' + path)
            else:
                with open(path, 'x') as f:
                    f.write(text)
        p = subprocess.run([sys.executable, TOOL, path, str(P)] + extra, capture_output=True, text=True, timeout=120)
        msg = (p.stdout + p.stderr).strip().splitlines()
        last = [m for m in msg if m.startswith('[') or m.startswith('error') or 'Traceback' in m or 'Error' in m]
        lastline = (last[-1] if last else (msg[-1] if msg else ''))[:230]
        tb = 'Traceback' in p.stderr
        ok = (want is None or p.returncode == want) and not tb
        nbad += not ok
        print('%s %-40s P=%-4s args=%-28s want=%-4s got=%d%s | %s' % ('OK ' if ok else 'BAD', name, P,
              ' '.join(extra)[:28], want, p.returncode, ' TRACEBACK' if tb else '', lastline.replace(ADV, 'ADV')))
    print('tests: %d, unexpected: %d' % (len(TESTS), nbad))


if __name__ == '__main__':
    main()
