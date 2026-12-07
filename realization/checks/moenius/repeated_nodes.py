"""Examples with repeated nodes for the remark after Proposition 'distinct nodes': q = 1, N = 2 rho, eta = 1 (my construction)"""
from core import *
def rk(M):
    M = [[Fr(x) for x in r] for r in M]; r = 0
    for j in range(len(M[0])):
        q = next((i for i in range(r, len(M)) if M[i][j]), None)
        if q is None: continue
        M[r], M[q] = M[q], M[r]
        for i in range(r+1, len(M)):
            f = M[i][j]/M[r][j]; M[i] = [a-f*b for a, b in zip(M[i], M[r])]
        r += 1
        if r == len(M): break
    return r
def repeated_nodes():
    for rho in range(2, 6):
        N = 2*rho; x = [0 if i % 4 in (0, 3) else 1 for i in range(N)]      # 0,1 | 1,0 | 0,1 | ...
        T = [[Fr(0)]*N for _ in range(N)]; B = [[Fr(0)]*N for _ in range(N)]
        for i in range(N-1):
            if i % 2 == 0: T[i][i+1] = Fr(1, x[i]-x[i+1]); T[i+1][i] = -T[i][i+1]
            else: assert x[i] == x[i+1]; T[i][i+1] = Fr(1)
            B[i+1][i] = 1/T[i][i+1]
        for j in range(2, N):                   # remove what is left of earlier unit rows: e_j - T_{j-1}/T_{j-1,j} = -T_{j-1,j-2} e_{j-2}/T_{j-1,j}
            c = B[j][j-1]*T[j-1][j-2]
            if c:                               # e_{j-2} = combination of earlier rows of T, modulo e_1
                for l in range(N): B[j][l] -= c*B[j-2][l]
        KK = [[(i == j)+(x[i]-x[j])*T[i][j] for j in range(N)] for i in range(N)]
        I = [[(i == j)-sum(B[i][l]*T[l][j] for l in range(N)) for j in range(N)] for i in range(N)]
        q = max(rk([r[k:] for r in T[:k]]) for k in range(1, N)); eta = rk(I); rr = rk(KK)
        print(f"repeated nodes: N={N}, rho={rr}, q={q}, eta={eta}; N <= rho q + eta: {N <= rr*q+eta}"); assert (rr, q, eta) == (rho, 1, 1)
