"""local17.py P [X0 X1]   [M]   Own code.  Sections 3 to 5 of ../../one_more/order17_32/NOTES.md with functionals modulo P, P >= 19, all nodes in F_P.
Input: a functional f1 on V_9 (values m_k = f1(t^k)) with k(k-1)(m_k-e1 m_(k-1)+e2 m_(k-2)) = eta0 m_k, k = 3..9, x != y, and v0 in V_5
 such that l1 = f1 J^2 kills Q_2(v0), dim Q_2(v0) = 6, and f1, g1, g2, l1, l2 are independent on V_7.
Tested: Lemma 1, Lemma 2, (R3); for every possible stage 16: Lemma 3 (exceptions: a second functional of order 9 ends at 16;
 as rows these are excluded by [G9], Proposition 4, and by (K0)), Corollary 4;
 then every possible stage 17 (node, coupling, entries), without the argument of Proposition 5: if dim T_7(17) = 1 and dim T_8(17) = 3, then
 the polynomial equation of Y1 or Y2 holds, with f != 0.  Last: do these polynomials satisfy (REC) for some e1, e2, eta'?
X0 X1: only x in X0..X1-1 (x < y), to split a run.   Polynomials: coefficient lists of length 12."""
import sys, itertools, collections
P = int(sys.argv[1]); X0, X1 = map(int, sys.argv[2:4]) if len(sys.argv) > 2 else (0, P); L = 12; inv = [0]+[pow(i, -1, P) for i in range(1, P)]
def T(f): assert f[-1] == 0; return [0]+f[:-1]
def J(f): assert f[-1] == 0; return [0]+[a*inv[i+1] % P if a else 0 for i, a in enumerate(f[:-1])]
def lc(*t): return [sum(a*f[i] for a, f in t) % P for i in range(L)]
def rref(M):
    M = [list(r) for r in M]; piv = []; r = 0
    for c in range(len(M[0]) if M else 0):
        k = next((i for i in range(r, len(M)) if M[i][c] % P), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]; a = inv[M[r][c] % P]; M[r] = [x*a % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]: a = M[i][c]; M[i] = [(x-a*y) % P for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    return M[:r], piv
rank = lambda M: len(rref(M)[1]) if M else 0
def null(M, n):
    R, piv = rref(M) if M else ([], []); out = []
    for c in range(n):
        if c not in piv:
            v = [0]*n; v[c] = 1
            for r, q in zip(R, piv): v[q] = -r[c] % P
            out.append(v)
    return out
def span_eq(a, b): return rank(a) == rank(b) == rank(a+b)
mono = lambda k: [int(i == k) for i in range(L)]
def S_poly():                                                 # tS
    q = 8; s, = null([[inv[(a+i+2) % P] for i in range(q+1)] for a in range(q)], q+1); return [0]+s+[0]*(L-q-2)
tS = S_poly()
def functionals():
    for x in range(X0, X1):
        for y in range(x+1, P):
            e1, e2 = x+y, x*y
            for eta in range(P):
                def rec(m, k):
                    if k == 10: yield m; return
                    a = (k*(k-1)-eta) % P; r = k*(k-1)*(e1*m[k-1]-e2*m[k-2]) % P
                    if a: yield from rec(m+[r*inv[a] % P], k+1)
                    elif r == 0:
                        for z in range(P): yield from rec(m+[z], k+1)
                for m1, m2 in [(1, z) for z in range(P)]+[(0, 1)]: yield from ((x, y, eta, m) for m in rec([0, m1, m2], 3))
cnt = collections.Counter(); cand = {}
W5 = [mono(k) for k in range(1, 6)]
words = lambda f: [f, T(f), T(T(f)), J(f), T(J(f)), J(J(f))]
QW = [words(f) for f in W5]
for x, y, eta, m in functionals():
    F1 = lambda f: sum(a*b for a, b in zip(f, m)) % P if not any(f[10:]) else 1/0
    l1 = [0]+[m[j+2]*inv[(j+1)*(j+2) % P] % P for j in range(1, 8)]
    ker = null([[sum(a*b for a, b in zip(QW[i][w], l1)) % P for i in range(5)] for w in range(6)], 5)
    if not ker: continue
    rows = [lambda f: F1(f), lambda f: F1(J(f)), lambda f: F1(lc((1, T(f)), (-x, f))), lambda f: F1(J(J(f))), lambda f: F1(lc((1, T(J(f))), (-x, J(f))))]
    M7 = [[r(mono(k)) for k in range(1, 8)] for r in rows]
    if rank(M7) < 5: cnt['R_7(15) not faithful'] += 1; continue
    for co in itertools.product(range(P), repeat=len(ker)):
        nz = next((a for a in co if a), 0)
        if nz != 1: continue
        v0 = lc(*[(sum(a*k[i] for a, k in zip(co, ker)) % P, W5[i]) for i in range(5)])
        if rank(words(v0)) < 6: cnt['dim Q_2(v0) < 6'] += 1; continue
        G = lambda f: lc((1, T(T(f))), (-(x+y), T(f)), (x*y, f))
        cnt['pairs (f1,v0)'] += 1
        u = J(J(v0)); B = G(v0); lift = lambda K: [[0]+k+[0]*(L-1-len(k)) for k in K]
        assert span_eq(lift(null(M7, 7)), [B, u])                                           # Lemma 1
        U8 = lift(null([[r(mono(k)) for k in range(1, 9)] for r in rows[:3]], 8)); six = [T(B), B, u, T(u), J(B), J(u)]
        rel = null([list(r) for r in zip(*six)], 6); assert len(U8) == 5 and span_eq(U8, six) and len(rel) == 1 and rel[0][0]     # Lemma 2
        r = [-a*inv[rel[0][0]] % P for a in rel[0]]                                          # TB = r1 B+r2 u+r3 Tu+r4 JB+r5 Ju
        ker1 = lift(null([m[1:]], 9)); good = F1(tS) == 0; cnt['f1(tS) = 0'] += good
        # stage 16: entries (u,B) = (p,q) up to a factor, node z; words with A are 0 there
        for z in range(P):
            for p16, q16 in [(1, a) for a in range(P)]+[(0, 1)]:
                if (z*q16-r[1]*q16-r[2]*p16-r[3]*z*p16) % P: continue
                ent = [z*q16, q16, p16, z*p16, 0, 0]; k = null([[a % P for a in ent[1:]]], 5); U816 = [lc(*zip(a, six[1:])) for a in k]
                Q1 = U816+[T(f) for f in U816]+[J(f) for f in U816]; cnt['stages 16'] += 1
                if not span_eq(Q1, ker1):                                         # then a second functional kills Q_1(U_8(16)); is it f -> f'(0)?
                    e1only = z == 0 and all(f[1] == 0 for f in Q1)
                    cnt["Lemma 3 fails, stage 16 acts as f'(0)" if e1only else 'Lemma 3 fails, node x or y' if z in (x, y) else 'LEMMA 3 FAILS, OTHER CASE'] += 1; continue
                if not good: continue
                cnt['stages 16 with f1(tS) = 0'] += 1
                assert v0[1] and x*y and p16 and r[1] == 0 and r[4] == 2                      # Corollary 4, form of (R3)
                ka, b, rh = r[3], -r[2] % P, -r[5] % P; mu = q16; N = lc((1, B), (-mu, u)); assert N[1]
                for c in range(P):                                                           # stage 17: a = a_(17,16), entries U, V of u, B
                    for a in (0, 1):
                        if a*(z-c) % P: continue                                             # Zu = ZB = 0 at 17
                        for U in range(P):
                            w = (2*a*mu+ka*c*U-b*U-rh*a) % P                                 # (R3) at 17: c V = w
                            for V in ([w*inv[c] % P] if c else range(P) if w == 0 else []):
                                cnt['stages 17'] += 1
                                if (V-mu*U) % P: continue                                    # dim T_7(17) = 1: nu_17 = 0
                                e17 = [V, U, c*U, a*mu, a]; e16 = [mu, 1, z, 0, 0]            # B, u, Cu, AB, Au
                                if rank([[t % P for t in e16], [t % P for t in e17]]) < 2: continue   # dim T_8(17) = 3
                                cnt['stages 17 as in (T)'] += 1
                                lhs = lc((1, T(N)), (-2, J(N))); R1 = lc((1, T(u)), (-z, u)); R2 = J(u)
                                f1_ = next((f for f in range(1, P) if lhs == lc((f, R1))), None); f2_ = next((f for f in range(1, P) if lhs == lc((f, R2))), None)
                                assert (f1_ is None) != (f2_ is None); kind = 'Y1' if f1_ else 'Y2'; cnt[kind] += 1
                                if kind == 'Y1': assert a == 1 and c == z
                                else: assert a == 0 and c != z
                                cand[kind, z if f1_ else -1, tuple(N)] = max(i for i in range(L) if u[i])
for k, v in cnt.items(): print('  %-38s %d' % (k, v))
# (REC): linear in E1 = e1, E2 = e2, eta'
hit = collections.Counter()
for (kind, z, N), D in cand.items():
    M = [0]*10
    for k in range(10):
        for j in range(k+1):                                                                 # (1-t)^k expanded
            bi = 1
            for i in range(j): bi = bi*(k-i)//(i+1)
            M[k] += (-1)**j*bi*sum(N[i]*inv[(i+j+1) % P] for i in range(L) if N[i])
        M[k] %= P
    for last in (9, 8, 7, 6):
        rws = [[k*(k-1)*-M[k-1] % P, k*(k-1)*M[k-2] % P, -M[k] % P, -k*(k-1)*M[k] % P] for k in range(3, last+1)]
        hit[kind, D, 'k = 3..%d' % last] += rank(rws) == rank([r[:3] for r in rws])
    hit[kind, D, 'polynomials N'] += 1
print('P =', P, 'x =', X0, '..', X1-1, ' different N (by system and D = deg u0), and how many satisfy (REC) for k = 3..9 and, as controls, for fewer k:')
for k in sorted(hit): print('  ', *k, hit[k])
