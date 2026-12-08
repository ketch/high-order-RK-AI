"""lemmas34.py: Lemmas 3 and 4 of growth12, exhaustively modulo primes (own code).
Lemma 3: special planes JU = <z1,z2>, t z1' = a z1-z2, (t-X) z2' = -n(n-a) z1, X = 1 (scaling), 2 <= a < n <= 9, N = n-a-1 >= 1.
 For every x, x', ka: dimension of the functionals F on t^d..t^(D+2) with F = 0 on Q_2(U) and F(T-x)(T-x') = ka F S^2 on t^d..t^D.
Lemma 4: psi C = h psi+mu psi A, chi A = psi (rho = 1), chi C = w chi+a1 psi+a2 psi A as functionals, for k = 7 and k = 9.
 All h, mu, w and all psi; a1, a2, chi(t) from a linear system. (D): if w = h then a1 = 0. Counted: solutions with (D) for which
 the condition (M9) for chi in R_(k+1) fails, that is, rows chi of order exactly k. Sorted by h and the support of psi."""
import sys
from itertools import product
def nullity(M, n, P):                       # dimension of the kernel of the rows M on F^n
    M = [r[:] for r in M]; rk = 0
    for c in range(n):
        p = next((i for i in range(rk, len(M)) if M[i][c] % P), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]; f = pow(M[rk][c], P-2, P); M[rk] = [x*f % P for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]: g = M[i][c]; M[i] = [(x-g*y) % P for x, y in zip(M[i], M[rk])]
        rk += 1
    return n-rk, [r for r in M[:rk]]
def lemma3(P):
    inv = lambda a: pow(a, P-2, P); out = {True: 0, False: 0}; pl = 0; sizes = set()
    for a in range(2, 9):
        for n in range(a+2, 10):
            al = {a: 1}
            for i in range(a, n): al[i+1] = al[i]*(i*(a-i)+n*(n-a))*inv((i+1)*(a-i-1) % P) % P
            z1 = [al.get(i, 0) for i in range(12)]; z2 = [al.get(i, 0)*(a-i) % P for i in range(12)]
            D, d = n-1, a-1; der = lambda z: [(i+1)*z[i+1] % P for i in range(11)]+[0]
            J = lambda q: [0]+[q[i]*inv(i+1) % P for i in range(11)]; T = lambda q: [0]+q[:11]
            U = [der(z1), der(z2)]; W = U+[f(u) for u in U for f in (J, T)]; W += [f(u) for u in W for f in (J, T)]
            assert all(q[i] == 0 for q in W for i in range(12) if not d <= i <= D+2)
            m = D+3-d; _, base = nullity([q[d:D+3] for q in W], m, P); pl += 1; sizes.add((n-a-1, m-len(base)))
            for x in range(P):
                for y in range(x, P):
                    for ka in range(P):
                        rel = []
                        for j in range(d, D+1):
                            r = [0]*m; r[j-d] = x*y % P; r[j+1-d] = -(x+y) % P; r[j+2-d] = (1-ka*inv((j+1)*(j+2))) % P; rel.append(r)
                        if nullity(base+rel, m, P)[0]: out[x == y] += 1
    print(f'Lemma 3, P = {P}: {pl} planes, (N, dim of F killing Q_2(U)) = {sorted(sizes)}; triples (x,x\',ka) with F != 0: x != x\': {out[False]}; control x = x\': {out[True]}', flush=True)
def lemma4(P, k):
    inv = lambda a: pow(a, P-2, P); I = [0]+[inv(i) for i in range(1, k+2)]; cnt = {}; con = 0
    for h, mu in product(range(P), range(P)):
        # all psi on t..t^k with (n+1-mu)P_(n+1) = (n+1) h P_n, n = 1..k-1
        sols = [[]]
        for n in range(0, k):
            new = []
            for s in sols:
                if n == 0: new += [[p] for p in range(P)]; continue
                c, rhs = (n+1-mu) % P, (n+1)*h*s[-1] % P
                if c: new.append(s+[rhs*inv(c) % P])
                elif rhs == 0: new += [s+[p] for p in range(P)]
            sols = new
        for s in sols:
            if not any(s): continue
            if next(x for x in s if x) != 1: continue                         # scaling
            p = [0]+s; sup = [i for i in range(1, k+1) if p[i]]
            if all(p[i] == 0 for i in range(2, k+1)): continue                 # psi A = 0 excluded by injectivity
            for w in range(P):
                # unknown a1, a2, ch = chi(t): n = 1: 2 P_1 = w ch+a1 P_1+a2 P_2/2; n >= 2: (n+1)P_n = w n P_(n-1)+a1 P_n+a2 P_(n+1)/(n+1), n <= k-1
                A = [[p[n], p[n+1]*I[n+1] % P, w if n == 1 else 0, ((n+1)*p[n]-(w*n*p[n-1] if n > 1 else 0)) % P] for n in range(1, k)]
                _, R = nullity(A, 4, P)
                if any(r[:3] == [0, 0, 0] for r in R): continue
                if w == h:
                    _, R = nullity(A+[[1, 0, 0, 0]], 4, P)                      # (D)
                    if any(r[:3] == [0, 0, 0] for r in R): con += 1; continue
                # (M9): (k+1) psi(t^k) = (chi C)(t^k) = w k P_(k-1)+a1 P_k+a2 (psi A)(t^k), only tested when a1 = a2 = 0 is forced
                forced = all(nullity([r[:3] for r in R]+[e], 3, P)[0] == nullity([r[:3] for r in R], 3, P)[0] for e in ([1, 0, 0], [0, 1, 0])) and all(r[3] == 0 for r in R if any(r[:2]))
                if forced and (k+1)*p[k] % P == w*k*p[k-1] % P: continue        # order >= k+1
                key = ('h != 0' if h else 'h = 0', 'first index %d' % min(sup) if h else 'support %s' % sup); cnt[key] = cnt.get(key, 0)+1
    print(f'Lemma 4, k = {k}, P = {P}: possible (h, mu, w, psi) with chi of order exactly k: {cnt}; excluded only by (D): {con}', flush=True)
if __name__ == '__main__':
    if sys.argv[1] == '3': lemma3(int(sys.argv[2]))
    else: lemma4(int(sys.argv[2]), int(sys.argv[3]))
