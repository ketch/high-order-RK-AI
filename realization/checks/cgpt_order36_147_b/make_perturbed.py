"""Negative control: copy a tableau file and add DELTA to one listed entry a_ij (exact decimal arithmetic).
usage: python3 make_perturbed.py IN OUT I J DELTA"""
import sys
from decimal import Decimal, getcontext
getcontext().prec = 400
fin, fout, I, J, delta = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], Decimal(sys.argv[5])
done = 0
with open(fin) as f, open(fout, 'x') as g:
    g.write('# NEGATIVE CONTROL (checker B): entry a %s %s of %s changed by %s\n' % (I, J, fin.split('/')[-1], sys.argv[5]))
    for line in f:
        w = line.split()
        if w and w[0] == 'a' and w[1] == I and w[2] == J:
            old = Decimal(w[3]); assert old != 0, 'choose a nonzero entry'
            new = old + delta
            print('old', w[3][:30], '... new - old =', new - old)
            line = 'a %s %s %s\n' % (I, J, format(new, 'e')); done += 1
        g.write(line)
assert done == 1
