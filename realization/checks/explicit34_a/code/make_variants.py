"""Make a negative-control variant (checker A): entry a(I,J) increased by 1e-60.
usage: python3 make_variants.py SRC DST I J"""
import sys
from decimal import Decimal, getcontext
getcontext().prec = 500
src, dst, I, J = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
out = []; done = False
for l in open(src):
    w = l.split()
    if w and w[0] == 'a' and w[1] == I and w[2] == J:
        old = Decimal(w[3]); new = old + Decimal('1e-60'); out.append(f'a {I} {J} {new}\n'); done = True
        print(f'a {I} {J}: changed by {new - old} (value {float(old):.6e})')
    else: out.append(l)
assert done
open(dst, 'x').write(f'# NEGATIVE CONTROL by checker A: a({I},{J}) increased by 1e-60\n' + ''.join(out))
