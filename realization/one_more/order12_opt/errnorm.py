"""Principal error norms of a tableau file (lines 'a i j value', 'b i value'), double precision, own tree generator (shares no code with family.hpp).
C_q = 2-norm over the rooted trees of order q of (b.Phi(t) - 1/gamma(t))/sigma(t).   usage: errnorm.py FILE [STAGES]"""
import sys, math, numpy as np
from collections import Counter
def load(f):
    L = [l.split() for l in open(f) if l.strip() and l[0] != '#']; s = max(int(w[1]) for w in L); A = np.zeros((s, s)); b = np.zeros(s)
    for w in L:
        if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = float(w[3])
        if w[0] == 'b': b[int(w[1])-1] = float(w[2])
    return A, b
def norms(A, b, qmax=13):
    s = len(b); T = []; out = {}                                 # T: (order, gamma, sigma, A Phi)
    def forests(m, top):                                        # multisets of trees, with multiplicities handled one tree at a time
        if m == 0: yield 1., 1., np.ones(s); return
        for i in range(top, -1, -1):
            o, g, sg, v = T[i]; k = 1; p = v
            while k*o <= m:
                for G, S, w in forests(m-k*o, i-1): yield G*g**k, S*sg**k*math.factorial(k), w*p
                k += 1; p = p*v
    for q in range(1, qmax+1):
        new = []; e2 = 0; mx = 0; r = 0; n = 0
        for G, S, w in forests(q-1, len(T)-1):
            n += 1; e = (b@w-1/(q*G))/S; e2 += e*e; mx = max(mx, abs(e)); r = max(r, abs((b@w)*q*G-1))
            if q < qmax: new.append((q, q*G, S, A@w))
        T += new; out[q] = (n, math.sqrt(e2), mx, r)
    return out
if __name__ == '__main__':
    A, b = load(sys.argv[1]); c = A.sum(1); o = norms(A, b); s = len(b); n, C, mx, r = o[13]
    print('%s: %d stages, max|a| %.4g, sum|b| %.4g, nodes in [%.4f, %.4f], trees of order 13: %d, C13 = %.4e (max %.2e), s C13^(1/12) = %.3f, largest |gamma b.Phi - 1| for orders <= 12: %.1e' % (sys.argv[1].split('/')[-1], s, abs(A).max(), abs(b).sum(), c.min(), c.max(), n, C, mx, s*C**(1/12), max(o[q][3] for q in range(1, 13))))
