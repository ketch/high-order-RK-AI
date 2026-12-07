"""Lemma 4 by exhaustion over a prime field, in a stronger form: X(s) = 0, one free row r, and rows s1, s2, s3 in V_{k+1} (b-stages or not) is impossible.
Run: python3 brute_lemma4.py P k      (P > k+3; done for (11,5), (13,5), (13,6))
Normal form (A injective): s1 A = r, s1 D = xi s1 + th r; s2 A = s1 + mu r, s2 D = c s2 + y s1 + x r; s3 A = s2 (after subtracting multiples of s1, s2), s3 D = c3 s3 + y3 s2 + x3 s1 + w3 r.
Only the moment relations (1), the equal-node conditions and independence of the functionals in degrees <= k are used, not (3)."""
import sys, itertools
P, k = int(sys.argv[1]), int(sys.argv[2]); assert P > k + 3
def solve(M, m):                                    # all solutions of M[:, :m] x = M[:, m] over F_P
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(m + 1):
        i = next((i for i in range(r, len(M)) if M[i][c] % P), None)
        if i is None: continue
        if c == m: return []
        M[r], M[i] = M[i], M[r]; v = pow(M[r][c], -1, P); M[r] = [x*v % P for x in M[r]]
        for j in range(len(M)):
            if j != r and M[j][c]: f = M[j][c]; M[j] = [(a - f*b) % P for a, b in zip(M[j], M[r])]
        piv.append(c); r += 1
    fr = [c for c in range(m) if c not in piv]; out = []
    for vals in itertools.product(range(P), repeat=len(fr)):
        x = [0]*m
        for c, v in zip(fr, vals): x[c] = v
        for i, c in enumerate(piv): x[c] = (M[i][m] - sum(M[i][f]*x[f] for f in fr)) % P
        out.append(x)
    return out
def rk(R):
    R = [r[:] for r in R]; n = 0
    for c in range(len(R[0])):
        i = next((i for i in range(n, len(R)) if R[i][c] % P), None)
        if i is None: continue
        R[n], R[i] = R[i], R[n]; v = pow(R[n][c], -1, P)
        for j in range(n + 1, len(R)): f = R[j][c]*v % P; R[j] = [(a - f*b) % P for a, b in zip(R[j], R[n])]
        n += 1
    return n
two = three = four = ladder = 0; other = {}
for xi in range(P):
    for th in range(P):
        # b_1..b_{k+1}: (j+1-th) b_{j+1} = xi b_j, j = 1..k
        eq = [[((j + 1 - th) % P if i == j + 1 else -xi % P if i == j else 0) for i in range(1, k + 2)] + [0] for j in range(1, k + 1)]
        for b in solve(eq, k + 1):
            nz = next((x for x in b if x), None)
            if nz != 1: continue                                                      # scaling
            if rk([b[:k], b[1:]]) < 2: continue                                       # s1, r independent in degrees <= k
            two += 1; B = lambda j: b[j-1]
            for mu in range(P):
                for t1 in range(P):
                    t = [t1] + [(B(j) + mu*B(j + 1)) % P for j in range(1, k + 1)]    # t_1..t_{k+1}
                    if rk([b[1:], b[:k], t[:k]]) < 3: continue
                    for c, y, x in solve([[t[j-1], B(j), B(j+1), (j + 1)*t[j] % P] for j in range(1, k + 1)], 3):
                        if c == xi and y: continue                                    # equal nodes at the last stages of s1, s2
                        three += 1
                        if xi and th == P - 1 and c == xi and y == 0: ladder += 1
                        else: key = (('xi != 0', 'xi = 0')[xi == 0], 'c = xi' if c == xi else 'c = 0' if c == 0 else 'c other', 'support of b: ' + ''.join('*' if v else '0' for v in b)); other[key] = other.get(key, 0) + 1
                        for v1 in range(P):
                            v = [v1] + t[:k]                                          # nu_1..nu_{k+1} of s3
                            if rk([b[1:], b[:k], t[:k], v[:k]]) < 4: continue
                            for c3, y3, x3, w3 in solve([[v[j-1], t[j-1], B(j), B(j+1), (j + 1)*v[j] % P] for j in range(1, k + 1)], 4):
                                if c3 == c and y3: continue
                                if c3 == xi and c == xi and x3: continue
                                if c3 == xi and c != xi and (y3*y*pow(xi - c, -1, P) + x3) % P: continue
                                four += 1
print(f'P = {P}, k = {k}: rows r,s1: {two}; r,s1,s2: {three} (ladder {ladder}, others {other}); r,s1,s2,s3: {four}')
assert four == 0
