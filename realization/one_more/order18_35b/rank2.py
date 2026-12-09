"""rank2.py NAME D DELTA: second computation of the rank modulo a prime (step (a) of prove.py), with another program (numba), another prime (2^31-1),
another elimination order (a pivot is the LAST nonzero column of a row in a lexicographic order of the monomials) and 64-bit arithmetic reduced at every step."""
import sys, time, numpy as np, numba as nb
from prove import Matrix

@nb.njit
def rank(ptr, col, val, n, p):
    used = np.zeros(n, np.bool_); C = [np.empty(0, np.int32) for _ in range(n)]; V = [np.empty(0, np.int64) for _ in range(n)]
    d = np.zeros(n, np.int64); r = 0
    for i in range(len(ptr)-1):
        hi = -1
        for j in range(ptr[i], ptr[i+1]): d[col[j]] = val[j] % p; hi = max(hi, col[j])
        lead = -1; cnt = 0
        for x in range(hi, -1, -1):
            y = d[x]
            if y == 0: continue
            if used[x]:
                c = C[x]; v = V[x]
                for j in range(len(c)): d[c[j]] = (d[c[j]]+(p-y)*v[j]) % p
            else:
                cnt += 1
                if lead < 0: lead = x
        if lead < 0: continue
        e = p-2; b = d[lead]; inv = 1
        while e:
            if e & 1: inv = inv*b % p
            b = b*b % p; e >>= 1
        c = np.empty(cnt, np.int32); v = np.empty(cnt, np.int64); k = 0
        for x in range(lead, -1, -1):
            if d[x]: c[k] = x; v[k] = d[x]*inv % p; d[x] = 0; k += 1
        assert k == cnt and v[0] == 1
        C[lead] = c; V[lead] = v; used[lead] = True; r += 1
    return r

if __name__ == '__main__':
    t = time.time(); M = Matrix(sys.argv[1], int(sys.argv[2]), tuple(map(int, sys.argv[3].split(',')))); n = len(M.cols)
    hom = [M.names.index(x) for x in ('n2', 'w1', 'w2', 'w3')]
    o = np.lexsort((M.cols, -M.E[:, hom].sum(1))); new = np.empty(n, np.int32); new[o] = np.arange(n)
    C = [new[c] for c in M.C]; od = sorted(range(len(C)), key=lambda i: (C[i].max(), len(C[i]), i))
    ptr = np.cumsum([0]+[len(C[i]) for i in od]); col = np.concatenate([C[i] for i in od]); val = np.concatenate([M.V[i] for i in od])
    r = rank(ptr, col, val, n, 2**31-1); print(' '.join(sys.argv[1:]), 'rank modulo 2^31-1:', r, 'of', n, 'columns, k =', n-r, '(%.0f s)' % (time.time()-t))
