"""Negative control for the Lemma 2 check of own_pairs.py: for every exact block B = (a, b] at level k with q >= 1 whose
interval is NOT contained in one exact block at level k+1, try the same comparison (operators on U_k(a)/U_k(b) read at
level k+1 and at level k+2). Lemma 2 does not apply; the comparison should fail (dimension mismatch or different
matrices) in at least some cases, which shows that the check in own_pairs.py can detect a difference.
usage: python3 -B neg_control_l2.py FILES"""
import sys
from collections import Counter
import numpy as np
from own_blocks import System, P

cnt = Counter()
for f in sys.argv[1:]:
    try:
        S = System(f)
    except ValueError:
        continue
    for k in range(1, S.K - 2):
        _, b0 = S.level(k)
        _, b1 = S.level(k + 1)
        for B in b0:
            if B['q'] == 0:
                continue
            a, b = B['a'], B['b']
            inside = any(B1['first'] <= a + 1 and b <= B1['last'] for B1 in b1)
            fb, q = S.quotient_ops(k, a, b)
            M0 = S.ops_on(fb, k, a, b, k + 1)
            try:
                M1 = S.ops_on(fb, k, a, b, k + 2)
                same = not (np.any((M0[0] - M1[0]) % P) or np.any((M0[1] - M1[1]) % P))
                res = 'same' if same else 'different matrices'
            except RuntimeError as ex:
                res = 'fails: ' + str(ex).split(':')[0][:40]
            cnt[('inside a level-(k+1) block' if inside else 'not inside', res)] += 1
for k, v in sorted(cnt.items()):
    print(k, v)
