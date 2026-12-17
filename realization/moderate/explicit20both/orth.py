"""orth.py FILE N m_left m_right p: test of the join condition B(U^R_l(m_right), U^L_k(m_left)) = 0 for k + l <= p-1 [N].
B(w, P) = int_0^1 w(1-t) P(t) dt (w in s = 1-t).  Prints, for each (k, l), the dimensions and the largest |B| relative to the norms."""
import sys
from ends import *
def Bf(w, P): return mp.fsum(w[a]*P[d]*mp.factorial(a)*mp.factorial(d)/mp.factorial(a+d+1) for a in range(len(w)) for d in range(len(P)))
def bases(A, b, c, n, jm, ml, mr):
    _, cl = left_kernels(A, b, c, n, jm, ml); _, cr = right_kernels(A, b, c, n, jm, mr)
    UL = {j: kernels([v[:n]+v[n:n+j+1] for v in cl[j-1]], n, j, list(range(ml))) for j in range(1, jm+1)}
    UR = {j: kernels([v[:n]+v[n:n+j+1] for v in cr[j-1]], n, j, list(range(n-mr, n))) for j in range(1, jm+1)}
    return UL, UR
if __name__ == '__main__':
    f, n, ml, mr, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); A, b, c = read(f, n); jm = p-1
    UL, UR = bases(A, b, c, n, jm, ml, mr); out = []
    for k in range(1, jm+1):
        for l in range(1, jm+1-k+1):
            if k+l > p-1 or not UL[k] or not UR[l]: continue
            m = max(abs(Bf(w, P)) for w in UR[l] for P in UL[k]); out.append((m, k, l, len(UL[k]), len(UR[l])))
    out.sort(reverse=True)
    for m, k, l, a, bb in out[:6]: print("k %2d l %2d  dim U^L %2d dim U^R %2d  max |B| %s" % (k, l, a, bb, mp.nstr(m, 3)))
