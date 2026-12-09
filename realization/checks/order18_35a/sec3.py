"""sec3.py P [STEP]: Section 3 of order18_35/NOTES.md (Lemmas 1 to 3, the form of (R3)) tested with functionals modulo P.

f1 is a functional on V_9 = <t..t^9> with f1(G w) = eta f1(J^2 w) for w in V_7, G = t^2-s t+g, s^2 != 4g  (this is (2.1)).
v0 in V_5 with dim Q_2(v0) = 6 is killed, with Q_2(v0), by psi = f1 J^2 (a functional on V_7).
All such pairs (f1, v0) up to scaling are listed; STEP > 1 takes only every STEP-th value of (s,g,eta).
Asserted, if the five functionals f1, f1J, f1t, f1J^2, f1tJ are independent on V_7 (R_7(15) is faithful, dimension 5):
 Lemma 1: their kernel in V_7 is <G v0, J^2 v0>.
 Lemma 2: U_8(15) (killed by f1, f1J, f1t in V_8) has dimension 5 and is spanned by the six words 1, t, J of G v0, J^2 v0; the one relation contains t G v0.
 (R3): if v0 has order 1 and g != 0:  t G v0 = 2 J(G v0)+ka t u0-b u0-rh J u0.
 Lemma 3: for every stage 16 (node c, entries B, u of the two columns, cB = (ka c-b)u, u != 0):  Q_1(U_8(16)) is the whole kernel of f1 in V_9,
 except if a second functional ph of order 9 ends at stage 16.  Then c is a root of G, and ph(t-c) has a nonzero f1-part (if phJ has one) or g2-part, against
 (D) at the stages 15 or 13, 14 ([G9], Proposition 4: stage 16 has order exactly 8).  So Lemma 3 needs the order of stage 16; functionals alone are not enough."""
import sys
P = int(sys.argv[1]); STEP = int(sys.argv[2]) if len(sys.argv) > 2 else 1
inv = [0]+[pow(i, -1, P) for i in range(1, P)]
# polynomials: lists of coefficients of t^1..t^9 (index 0 = t^1)
N = 9
def T(p): assert p[-1] == 0; return [0]+p[:-1]
def J(p): assert p[-1] == 0; return [0]+[p[i]*inv[(i+2) % P] % P for i in range(N-1)]
def lin(*c): return [sum(a*p[i] for a, p in c) % P for i in range(N)]
def ev(f, p): return sum(a*b for a, b in zip(f, p)) % P
def red(rows):
    rows = [list(r) for r in rows]; piv = []; k = 0; n = len(rows[0])
    for c in range(n):
        i = next((i for i in range(k, len(rows)) if rows[i][c] % P), None)
        if i is None: continue
        rows[k], rows[i] = rows[i], rows[k]; q = inv[rows[k][c]]; rows[k] = [x*q % P for x in rows[k]]
        for i in range(len(rows)):
            if i != k and rows[i][c]: q = rows[i][c]; rows[i] = [(x-q*y) % P for x, y in zip(rows[i], rows[k])]
        piv.append(c); k += 1
        if k == len(rows): break
    return rows[:k], piv
def rank(rows): return len(red(rows)[0])
def null(rows, n):
    R, piv = red(rows); out = []
    for f in range(n):
        if f in piv: continue
        v = [0]*n; v[f] = 1
        for r, p in zip(R, piv): v[p] = -r[f] % P
        out.append(v)
    return out
E = [[int(i == j) for i in range(N)] for j in range(N)]
def functional(f, op, deg): return [ev(f, op(E[i])) for i in range(deg)]
def recs(s, g, eta):
    """all f1 = (F_1..F_9) up to a factor"""
    out = []
    def go(F):
        k = len(F)+1
        if k == 10:
            nz = next((x for x in F if x), 0)
            if nz == 1: out.append(F)
            return
        q = (1-eta*inv[(k*(k-1)) % P]) % P; rhs = (s*F[-1]-g*F[-2]) % P
        if q: go(F+[rhs*inv[q] % P])
        elif rhs == 0:
            for x in range(P): go(F+[x])
    for a, b in [(1, x) for x in range(P)]+[(0, 1), (0, 0)]: go([a, b])
    return out
cnt = dict(f1=0, pairs=0, faithful=0, order1=0, stage16=0, b0=0, exception=0, exc_f1=0, exc_g2=0); idx = 0
for s in range(P):
    for g in range(P):
        if (s*s-4*g) % P == 0: continue
        for eta in range(P):
            idx += 1
            if idx % STEP: continue
            for F in recs(s, g, eta):
                cnt['f1'] += 1; psi = [F[j+1]*inv[((j+1)*(j+2)) % P] % P for j in range(1, 8)]          # psi(t^j) = F_(j+2)/((j+1)(j+2)), j = 1..7
                if not any(psi): continue
                ps = psi+[0, 0]; words = [lambda p: p, T, lambda p: T(T(p)), J, lambda p: T(J(p)), lambda p: J(J(p))]
                V = null([functional(ps, w, 5) for w in words], 5)
                if not V: continue
                cand = [V[0]] if len(V) == 1 else V+[[(x+y) % P for x, y in zip(V[0], V[1])]]
                for v in cand:
                    v0 = v+[0]*4
                    if rank([w(v0) for w in words]) < 6: continue
                    cnt['pairs'] += 1; Gv = lin((1, T(T(v0))), (-s, T(v0)), (g, v0)); u0 = J(J(v0))
                    R7 = [functional(F, w, 7) for w in (lambda p: p, J, T, lambda p: J(J(p)), lambda p: T(J(p)))]
                    if rank(R7) < 5: continue
                    cnt['faithful'] += 1; K = null(R7, 7)
                    assert len(K) == 2 and rank(K+[Gv[:7], u0[:7]]) == 2 == rank([Gv, u0])                              # Lemma 1
                    R8 = [functional(F, w, 8) for w in (lambda p: p, J, T)]; U8 = null(R8, 8)
                    six = [Gv, u0, T(Gv), T(u0), J(Gv), J(u0)]
                    assert len(U8) == 5 and rank(six) == 5 == rank([x[:8] for x in six]+U8)                              # Lemma 2
                    rel = null([[x[i] for x in six] for i in range(N)], 6); assert len(rel) == 1 and rel[0][2]
                    q = inv[rel[0][2]]; rel = [-x*q % P for x in rel[0]]                                                 # t G v0 = sum rel_i six_i, i != 2
                    if not (v0[0] and g): continue
                    cnt['order1'] += 1; assert rel[0] == 0 and rel[4] == 2                                               # (R3)
                    b, ka = -rel[1] % P, rel[3]; cnt['b0'] += b == 0
                    for c in range(P):
                        for B in range(P):                                                                             # u_16 = 1
                            if (c*B-ka*c+b) % P: continue
                            cnt['stage16'] += 1
                            U = [lin((1, Gv), (-B, u0)), lin((1, T(u0)), (-c, u0)), J(Gv), J(u0)]                       # U_8(16)
                            Q1 = U+[T(x) for x in U]+[J(x) for x in U]; assert all(ev(F, x) == 0 for x in Q1)
                            if rank(Q1) == 8: continue                                                                  # Lemma 3
                            cnt['exception'] += 1; A2 = null(Q1, 9); assert len(A2) == 2 and (c*c-s*c+g) % P == 0      # a second functional ph of order 9
                            ph = A2[0] if rank([F, A2[0]]) == 2 else A2[1]; phS = functional(ph, J, 8); phT = [(x-c*y) % P for x, y in zip(functional(ph, T, 8), ph)]
                            co = (s-c) % P                                                                             # the other root of G
                            for root in (c, co):                                                                       # basis f1, g1 = f1J, g2 = f1(t-root) on V_8
                                g1 = functional(F, J, 8); g2 = [(x-root*y) % P for x, y in zip(functional(F, T, 8), F)]; M = [F[:8], g1, g2]
                                assert rank(M) == 3 == rank(M+[phS, phT])
                                def coord(r): k = null([[m[i] for m in M]+[r[i]] for i in range(8)], 4); return [-x*inv[k[0][3]] % P for x in k[0][:3]]
                                al, be, ga = coord(phS); al2, be2, ga2 = coord(phT)
                                # (if c != root, ph is normalized so that ph(t-c) has no f1-part: subtract a multiple of f1)
                                # contradiction with (D) in both cases: the part of ph(C-c) that must vanish at the stages with node c is not 0
                                if al and root == c: assert al2; cnt['exc_f1'] += 1
                                if not al and root == co: assert ga and (ga2-al2*inv[(co-c) % P]-ga) % P == 0; cnt['exc_g2'] += 1
print('P = %d, step %d: %s; no assertion failed' % (P, STEP, cnt))
