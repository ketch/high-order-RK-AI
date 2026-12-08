"""Independent check of gamma_coeff.py: P_i by direct evaluation of one step (no expansion), in rational arithmetic.
usage: python3 gamma_check.py methods/file.txt delta samples"""
import sys, random
from fractions import Fraction as F
from gamma_coeff import read, monomials
def step(A, b, xi, K, one):
    """coefficients of u_k, u_{k-1}, ..., u_{k-K} in the new u_k. xi[j][l], l = 0..K-1; row vectors over the cells"""
    s = len(b); z = one - one; U = []
    for i in range(s):      # U[i][l] = vector of coefficients for cell k-l
        rows = []
        for l in range(K + 1):
            v = [z]*(K + 1); v[l] = one
            if l < K:
                for j in range(i):
                    if A[i][j] != 0:
                        f = A[i][j]*xi[j][l]; v = [x + f*(p - q) for x, p, q in zip(v, U[j][l+1], U[j][l])]
            rows.append(v)
        U.append(rows)
    v = [z]*(K + 1); v[0] = one
    for j in range(s):
        f = b[j]*xi[j][0]; v = [x + f*(p - q) for x, p, q in zip(v, U[j][1], U[j][0])]
    return v
if __name__ == "__main__":
    A, b = read(sys.argv[1]); s = len(b); d = F(sys.argv[2]); rng = random.Random(1); P = monomials(A, b); K = s + 1
    for t in range(3):
        xi = [[F(rng.randint(0, 9), 7) for _ in range(K)] for _ in range(s)]; v = step(A, b, xi, K, F(1))
        for i in range(s + 1):
            w = F(0)
            for m, (sg, C) in P[i].items():
                p = sg*C
                for j, l in m: p *= xi[j][l]
                w += p
            assert w == v[i]
    print('expansion agrees with direct evaluation at 3 random rational points')
    Af = [[float(x) for x in r] for r in A]; bf = [float(x) for x in b]; lo = 9; df = float(d)
    for t in range(int(sys.argv[3])):
        pr = rng.random(); xi = [[df if rng.random() < pr else 0. for _ in range(K)] for _ in range(s)]; lo = min(lo, min(step(Af, bf, xi, K, 1.)[:s+1]))
    print('delta', d, 'least P_i at random vertices of [0,delta]^N:', lo)
