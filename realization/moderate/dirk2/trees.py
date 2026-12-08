"""Order conditions of all rooted trees, tested from A and b only (numpy arrays of any dtype).
Trees of size n are generated as multisets of smaller trees.  max_defect(A,b,p) returns, for each order, the largest
|gamma(t) b Phi(t) - 1|."""
import numpy as np
def max_defect(A, b, p, stagewise=False):
    c = A.sum(1); one = np.array([b[0]*0+1]*len(b)) if A.dtype == object else np.ones(len(b)); size, vec = [], []; out = []
    for n in range(1, p+1):
        end = len(size); worst = 0; new = []
        def rec(rem, lo, v):
            nonlocal worst
            if rem == 0:
                d = abs(n*(b@v)-1); worst = max(worst, d); new.append(v); return
            for i in range(lo, end):
                if size[i] > rem: break
                rec(rem-size[i], i, v*vec[i])
        rec(n-1, 0, one)
        if n < p:
            V = np.array(new); W = n*(V@A.T)     # gamma-scaled: exact value of A-row is c^n
            for w in W: size.append(n); vec.append(w)
        out.append(float(worst))
    return out
