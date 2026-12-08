"""typeN2b.py: exhaustive test over F_P of the two exclusions in Theorem 2 of dirk/lower2 (Section 4).   python3 typeN2b.py P TYPE(N|O) DR(1|0)
For type N (and, as a comparison, type O with every degree larger by one: Lemmas D(ii), E of dirk/lower).
Rows are given by their moment sequences, index 1..; (rA)_j = y_(j+1), (rD)_j = (j+o) y_(j+1), o = 0 in type N (original D), 1 in type O.
Case I : dimensions 1,2,3,4 (growth one at K = 3,4,5): rows s_1..s_5.   Case II: dimensions 1,2,3,5,6: rows s_1..s_4, r_1, r_2, ...
Used: (1), (2), zero rule (Lemma 8) for the rows that end at the first stage after the determined ones, (E), (DR) (can be switched off as a control).
t is scaled so that the pair (diagonal entry, node) of the last pair of rows is (0,0), (0,1) or (1,*)."""
import sys
from itertools import product
P = int(sys.argv[1]) if len(sys.argv) > 1 else 13
def rref(A):
    A = [list(r) for r in A]; pc = []; r = 0; n = len(A[0]) if A else 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c]), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]; iv = pow(A[r][c], -1, P); A[r] = [x*iv % P for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]: f = A[i][c]; A[i] = [(x-f*y) % P for x, y in zip(A[i], A[r])]
        pc.append(c); r += 1
        if r == len(A): break
    return A[:r], pc
def kernel(A, n):
    R, pc = rref(A); out = []
    for f in range(n):
        if f not in pc:
            v = [0]*n; v[f] = 1
            for i, c in enumerate(pc): v[c] = -R[i][f] % P
            out.append(v)
    return out
rank = lambda A: len(rref(A)[0])
def points(B):
    for l in range(len(B)):
        for c in product(range(P), repeat=len(B)-l-1):
            yield [(B[l][j]+sum(x*B[l+1+i][j] for i, x in enumerate(c))) % P for j in range(len(B[l]))]
def zero3(a): return any(a[i] == a[i+1] == a[i+2] == 0 for i in range(len(a)-2))
def AD(y, L, o): return [y[j+1] for j in range(L)], [(j+1+o)*y[j+1] % P for j in range(L)]
def below(y, L, o, DR):
    """y with >= L+1 entries whose yA-ka y, yD-la y are multiples of ONE earlier row u (entries 1..L, zero rule).  Yields (ka, la, u, al, th)"""
    a, d = AD(y, L, o)
    for ka in range(P):
        g = [(a[j]-ka*y[j]) % P for j in range(L)]
        for la in range(P):
            h = [(d[j]-la*y[j]) % P for j in range(L)]
            if any(g): u, al = g, 1
            elif any(h): u, al = h, 0
            else: continue                                           # (E)
            i = next(j for j in range(L) if u[j]); th = h[i]*pow(u[i], -1, P) % P
            if any((h[j]-th*u[j]) % P for j in range(L)) or zero3(u): continue
            yield ka, la, u, al, th
def top(K, o):
    """pairs r_1 (K entries), r_2 (K+1 entries)"""
    for ka, la in [(0, 0), (0, 1)]+[(1, l) for l in range(P)]:
        for th in range(P+1):
            A = []
            for j in range(K):
                e = [0]*(K+1)
                if th < P: e[j+1] = (j+1+o-th) % P; e[j] = (e[j]-la+th*ka) % P
                else: e[j+1] = 1; e[j] = -ka % P
                A.append(e)
            for y in points(kernel(A, K+1)):
                a, d = AD(y, K, o); u = [((a[j]-ka*y[j]) if th < P else (d[j]-la*y[j])) % P for j in range(K)]
                if any(u) and not zero3(u): yield u, y, ka, la, (1, th) if th < P else (0, 1)
def extend(rows, rel, las, K, o, DR):
    """rows[0] has K entries, the others K+1; rel[t] = coefficients (A then D) of rows[t] on rows[0..t-1], rel[t] = (ka, la, al list, be list).  Yields one more row"""
    i = len(rows); n = K+1+2*i
    for ka in range(P):
        for la in range(P):
            A = []
            for j in range(K):
                e = [0]*n; h = [0]*n; e[j+1] = 1; e[j] = -ka % P; h[j+1] = (j+1+o) % P; h[j] = (h[j]-la) % P
                for t in range(i): e[K+1+t] = -rows[t][j] % P; h[K+1+i+t] = -rows[t][j] % P
                A += [e, h]
            ker = kernel(A, n); triv = []
            for t in range(1, i):                                    # rows[t] itself: rA - ka r = (ka_t-ka) r + ...
                kt, lt, al, be = rel[t]; v = list(rows[t])+[0]*(2*i)
                for s in range(t): v[K+1+s] = al[s]; v[K+1+i+s] = be[s]
                v[K+1+t] = (kt-ka) % P; v[K+1+i+t] = (lt-la) % P; triv.append(v)
            cmp, cur = [], list(triv); r0 = rank(cur) if cur else 0
            for v in ker:
                if rank(cur+[v]) > r0: cur.append(v); cmp.append(v); r0 += 1
            for v in points(cmp):
                if rank([w[K+1:] for w in triv]+[v[K+1:]]) == rank([w[K+1:] for w in triv]): # some v + combination has all coefficients 0, unless the dependency is among triv
                    continue
                if DR and la == las[-1] and v[K+1+i+i-1]: continue
                yield v[:K+1], (ka, la, v[K+1:K+1+i], v[K+1+i:]), la
def caseI(o, DR):
    cnt = [0, 0, 0]
    for s3, s4, ka4, la4, (al, th) in top(5, o):
        cnt[0] += 1; ok = []
        for ka3, la3, s2, a3, t3 in below(s3, 4, o, DR):
            if DR and la3 == la4 and th: continue
            for ka2, la2, s1, a2, t2 in below(s2, 3, o, DR):
                if DR and la2 == la3 and t3: continue
                ok.append(la3); break
        if not ok: continue
        cnt[1] += 1
        if any(True for _ in extend([s3, s4], [None, (ka4, la4, [al], [th])], [None, la4], 5, o, DR)): cnt[2] += 1
    return cnt
def caseII(o, DR):
    cnt = [0, 0, 0, 0]
    for r1, r2, kb, lb, (al, th) in top(6, o):
        cnt[0] += 1; found = False; dep = False
        for ka1 in range(P):
            for la1 in range(P):
                if DR and la1 == lb and th: continue
                a, d = AD(r1, 5, o); G = [(a[j]-ka1*r1[j]) % P for j in range(5)]; H = [(d[j]-la1*r1[j]) % P for j in range(5)]
                if rank([G, H]) < 2: dep = True; continue               # <s_3,s_4> not determined; counted separately
                for s3, s4 in [(H, G)]+[([(x+c*y) % P for x, y in zip(G, H)], H) for c in range(P)]:   # s_3: all points of the plane <G,H>; s_4: a complement
                    for ka3, la3, s2, a3, t3 in below(s3, 4, o, DR):
                        if not any(not (DR and la2 == la3 and t3) for ka2, la2, s1, a2, t2 in below(s2, 3, o, DR)): continue
                        # s_4: s_4A - ka s_4, s_4D - la s_4 in <s_3, s_2> on 1..4
                        a4, d4 = AD(s4, 4, o); w3, w2 = s3[:4], s2
                        for k4 in range(P):
                            g = [(a4[j]-k4*s4[j]) % P for j in range(4)]
                            if rank([w3, w2, g]) > 2: continue
                            for l4 in range(P):
                                h = [(d4[j]-l4*s4[j]) % P for j in range(4)]
                                if rank([w3, w2, h]) > 2: continue
                                assert rank([w3, w2]) == 2
                                be = next(x for x in range(P) if rank([w2, [(h[j]-x*w3[j]) % P for j in range(4)]]) < 2)
                                if DR and l4 == la3 and be: continue
                                # (DR) for r_1 and s_4: coefficient of s_4 in r_1D = H + la_1 r_1, H = x s_3 + y s_4
                                y = next(y for y in range(P) if rank([s3, [(H[j]-y*s4[j]) % P for j in range(5)]]) < 2)
                                if DR and la1 == l4 and y: continue
                                found = True
        if found:
            cnt[1] += 1
            if chain(r1, r2, kb, lb, al, th, o, DR): cnt[2] += 1
        if dep and chain(r1, r2, kb, lb, al, th, o, DR): cnt[3] += 1
    return cnt
memo = {}
def chain(r1, r2, kb, lb, al, th, o, DR):
    """do rows r_3, r_4 exist?  (needed in the proof: Lemma B(ii))"""
    key = (tuple(r2), kb, lb, al, th, o, DR)
    if key not in memo:
        memo[key] = False; rel = [None, (kb, lb, [al], [th])]
        for y, rl, l3 in extend([r1, r2], rel, [None, lb], 6, o, DR):
            if any(True for _ in extend([r1, r2, y], rel+[rl], [None, lb, l3], 6, o, DR)): memo[key] = True; break
    return memo[key]
if __name__ == '__main__':
    o, DR = {'N': 0, 'O': 1}[sys.argv[2]], sys.argv[3] == '1'
    print('P = %d, type %s, (DR) %s' % (P, sys.argv[2], DR))
    print('  case I : pairs s_3,s_4: %d; s_1, s_2 exist: %d; s_5 exists: %d' % tuple(caseI(o, DR)), flush=True)
    print('  case II: pairs r_1,r_2: %d; s_1..s_4 fit: %d; also r_3, r_4 exist: %d; pairs with r_3, r_4 for which r_1(A-ka), r_1(D-la) can be dependent: %d' % tuple(caseII(o, DR)), flush=True)
