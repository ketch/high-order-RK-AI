"""Reproduce the four rows of the table in Zhang's archive
(external/RKResearch/ai-generated/research/rk-filtered-exact-order-verification/README.md, replay.log) with this tool:

  13-stage strict SDIRK over F_193, P = 9: all conditions, 88 candidates, 21 retained
  same, P = 10: first failure at 10, 89 candidates, 22 retained
  55-stage implicit-midpoint extrapolation DIRK over F_193, P = 20: all conditions, 1134 candidates, 74 retained
  same, P = 21: first failure at 21, 1135 candidates, 75 retained

The SDIRK residues are copied from replay.js (13 x 13 matrix and b, residues mod 193; D. K. Zhang). The DIRK is rebuilt
over Q by make_inputs.dirk_midpoint(10) (the construction of replay.js, dirkMidpoint) and reduced mod 193 by the tool.
The candidate and retained counts are invariants of the span closure (they depend only on the dimension increments of
the span per grade), so they must agree exactly, except the count at a failure, which depends on the order inside a
grade; both programs schedule in the same order. The DIRK is also checked exactly over Q (P = 20 and 21).
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from make_inputs import dirk_midpoint  # noqa: E402
from rings import PrimeField, NumberRing  # noqa: E402
from spancheck import check  # noqa: E402

SDIRK_A = [[127, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [169, 127, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
           [85, 0, 127, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 101, 140, 127, 0, 0, 0, 0, 0, 0, 0, 0, 0],
           [0, 181, 112, 0, 127, 0, 0, 0, 0, 0, 0, 0, 0], [188, 51, 33, 73, 98, 127, 0, 0, 0, 0, 0, 0, 0],
           [0, 55, 175, 41, 94, 42, 127, 0, 0, 0, 0, 0, 0], [0, 162, 147, 32, 1, 123, 0, 127, 0, 0, 0, 0, 0],
           [0, 35, 156, 171, 148, 131, 31, 176, 127, 0, 0, 0, 0], [0, 38, 192, 81, 121, 9, 110, 131, 0, 127, 0, 0, 0],
           [0, 111, 88, 18, 83, 31, 9, 54, 138, 156, 127, 0, 0], [0, 46, 191, 124, 133, 60, 159, 24, 125, 6, 0, 127, 0],
           [0, 14, 62, 22, 46, 54, 173, 72, 140, 37, 56, 36, 127]]
SDIRK_B = [0, 0, 0, 101, 100, 0, 63, 124, 112, 136, 178, 186, 159]


def run(name, A, b, p, R, expect):
    t0 = time.time()
    Ae = [[R.from_rational(x) for x in row] for row in A]
    be = [R.from_rational(x) for x in b]
    r = check(Ae, be, p, R)
    got = (r['fail_order'], r['evaluated'], r['retained'])
    ok = expect is None or got == expect
    print('%-34s P=%2d: first failure %s, %d candidates, %d retained (expected %s) %.2f s %s' % (
        name, p, got[0], got[1], got[2], expect, time.time() - t0, 'AGREE' if ok else 'DISAGREE'))
    return ok


def main():
    F193 = PrimeField(193)
    ok = True
    ok &= run('SDIRK 13 stages over F_193', SDIRK_A, SDIRK_B, 9, F193, (None, 88, 21))
    ok &= run('SDIRK 13 stages over F_193', SDIRK_A, SDIRK_B, 10, F193, (10, 89, 22))
    A, b = dirk_midpoint(10)
    ok &= run('midpoint DIRK 55 stages over F_193', A, b, 20, F193, (None, 1134, 74))
    ok &= run('midpoint DIRK 55 stages over F_193', A, b, 21, F193, (21, 1135, 75))
    Q = NumberRing([0, 1])
    ok &= run('midpoint DIRK 55 stages over Q', A, b, 20, Q, (None, 1134, 74))
    ok &= run('midpoint DIRK 55 stages over Q', A, b, 21, Q, None)
    print('all agree:', ok)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
