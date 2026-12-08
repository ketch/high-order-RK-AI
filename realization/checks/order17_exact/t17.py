"""All rooted trees by spans [N] for a tableau file (lines a i j value, b i value). usage: t17.py FILE [i j EPS: a_ij is changed by EPS]"""
import sys, time
import numpy as np, spans17 as sp
from fractions import Fraction as F
def load(fn):
    A = np.array([[0]*35 for _ in range(35)], dtype=object); b = np.array([0]*35, dtype=object)
    for l in open(fn):
        t = l.split()
        if t and t[0] in ('a', 'b'):
            x = F(t[-1]); x = (x.numerator << sp.Q)//x.denominator
            if t[0] == 'a': A[int(t[1])-1, int(t[2])-1] = x
            else: b[int(t[1])-1] = x
    return A, b
if __name__ == '__main__':
    A, b = load(sys.argv[1])
    if len(sys.argv) > 4: A[int(sys.argv[2])-1, int(sys.argv[3])-1] += int(F(sys.argv[4])*2**sp.Q)
    t0 = time.time(); r = sp.trees(A, b, 17, int(F(1, 10**60)*2**sp.Q)); print('   max defect of the orders 1..17:', sp.sh(max(r[k] for k in range(1, 18))), '; order 18:', sp.sh(r[18])); print('   time %.0f s' % (time.time()-t0))
