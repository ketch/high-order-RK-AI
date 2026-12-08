"""Own test modulo P [M] of the two uses of Lemma 3 in the other direction: ALL functionals F on V_(j+2) with F(T-x)(T-x') = ka FS^2 on V_j, x != x', all ka, modulo P.
 j = 8 (growth12, Section 3): the seven rows FS^iT^j, i+j <= 3, j <= 1 have rank 6 on V_8;   j = 6 (Section 4.2, type B): the five rows with i+j <= 2 have rank 4 on V_6.
 U = common kernel, a plane.  Counted: dim Q_1(U) <= 4 and F kills Q_2(U); of these U without a monomial, and of these the special planes of [G9], Lemma 3 (a)
 (t z1' = a z1-z2, (t-X) z2' = -n(n-a) z1, all X != 0 and 2 <= a, a+2 <= n <= j+1 modulo P), which must be 0.  Planes of other forms do occur; they are excluded by Lemma 3 (a), not by Lemma 3 of growth12.
 For j = 8 the rows FS^3, FTS^2 on V_8 need F(t^11), which is a free number (the value of the row l = f1A of R_9 at t^9); l' A = FTS^2 at t^8 involves the same number.   Scaling: x = 1, or x = 0 and x' = 1.   python3 planes_back.py P j"""
import sys, itertools
P, jj = int(sys.argv[1]), int(sys.argv[2]); m = jj+2+(jj == 8); inv = [0]+[pow(i, P-2, P) for i in range(1, P)]
def red(M, n):
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(n):
        j = next((i for i in range(r, len(M)) if M[i][c]), None)
        if j is None: continue
        M[r], M[j] = M[j], M[r]; f = inv[M[r][c]]; M[r] = [v*f % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]: f = M[i][c]; M[i] = [(a-f*b) % P for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    return M, piv
def null(M, n):
    M, piv = red(M, n); out = []
    for c in range(n):
        if c not in piv:
            v = [0]*n; v[c] = 1
            for i, p in enumerate(piv): v[p] = -M[i][c] % P
            out.append(v)
    return out
rank = lambda M: len(red(M, len(M[0]))[1])
S = lambda f: [f[i+1]*inv[i+2] % P for i in range(len(f)-1)]          # index i for t^(i+1)
T = lambda f: f[1:]
L = m+1
J = lambda p: [0]+[p[i]*inv[i+2] % P for i in range(L-1)]; X = lambda p: [0]+p[:-1]
spec = set()
canon = lambda U: tuple(tuple(r) for r in red(U, len(U[0]))[0])
for n in range(4, jj+2):
    for a in range(2, n-1):
        E = []
        for i in range(n+1):
            r = [0]*(2*n+2); r[i] = (i-a) % P; r[n+1+i] = 1; E.append(r); r = [0]*(2*n+2); r[i] = n*(n-a) % P; r[n+1+i] = i
            if i < n: r[n+2+i] = -(i+1) % P
            E.append(r)
        Z = null(E, 2*n+2); assert len(Z) == 1
        for c in range(1, P): spec.add(canon([[(i+2)*w[i+2]*pow(c, i, P) % P if i+2 <= n else 0 for i in range(jj)] for w in (Z[0][:n+1], Z[0][n+1:])]))
bad = 0
tot = full = low = pl = q4 = kill = nomon = 0
for x, xs in [(1, [v for v in range(P) if v != 1]), (0, [1])]:
    for y in xs:
        for ka in range(P):
            B = null([[(x*y*(i == n)-(x+y)*(i == n+1)+(1-ka*inv[n+1]*inv[n+2])*(i == n+2)) % P for i in range(1, m+1)] for n in range(1, jj+1)], m)
            for c in itertools.product(range(P), repeat=len(B)):
                if next((v for v in c if v), 0) != 1: continue
                F = [sum(a*b[i] for a, b in zip(c, B)) % P for i in range(m)]; tot += 1; s = S(F); t = T(F); s2 = S(s); ts = S(t); R = [F, s, t, s2, ts]+([S(s2), S(ts)] if jj == 8 else [])
                K = null([r[:jj] for r in R], jj); want = len(R)-1
                if len(K) == jj-len(R): full += 1; continue
                if len(K) != 2: low += 1; continue
                pl += 1; U = [k+[0]*(L-jj) for k in K]; Q1 = U+[X(u) for u in U]+[J(u) for u in U]
                if rank(Q1) > 4: continue
                q4 += 1; Q2 = Q1+[X(u) for u in Q1]+[J(u) for u in Q1]
                if any(sum(a*b for a, b in zip(F, q)) % P for q in Q2): continue
                kill += 1; nm = all(rank([[u[i] for i in range(L) if i != j] for u in U]) == 2 for j in range(L)); nomon += nm; bad += canon(K) in spec
print(f'P = {P}, j = {jj}: {tot} functionals F; full rank {full}; rank one less (U a plane) {pl}; lower rank {low};  dim Q_1(U) <= 4: {q4};  and F kills Q_2(U): {kill};  of these U without monomials: {nomon}, special planes: {bad}   (number of special planes: {len(spec)})')
