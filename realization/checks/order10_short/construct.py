"""14-stage tableaux over F_P satisfying the 512 caterpillar conditions through order 10, at primes where a final system of PROOF.md is solvable (primes.py).
Construction.  The dual basis is built along the supports that the proof predicts: row r has last stage r, length (level) lev[r] and acts on E_{9-lev} through the polynomial only, i.e. as a
functional f_r on P_{9-lev}.  If for every r the functionals P -> f_r(JP) and P -> f_r((t-c_r)P) on P_{8-lev} are combinations of the f_j with j < r, lev[j] <= lev[r]+1, the coefficients are the
rows of A (strictly lower) and C - c_r, and b w eta = <w^1> follows by induction on |w| <= 9.  For equal consecutive nodes the coefficient of C at r-1 must be 0; then C is semisimple, and a
triangular change of basis makes it diagonal.  Scaling the stages makes eta = 1.     Run: python3 construct.py   (writes tableau_F<P>_<case>.txt)"""
import random, sys
def run(P, left, right, c, d, a=None, b=None, seed=1, tries=4000, datum=False, mid=None):
    rng = random.Random(seed); inv = lambda x: pow(x, -1, P)
    def mul(f, g):
        h = [0]*(len(f) + len(g) - 1)
        for i, x in enumerate(f):
            for j, y in enumerate(g): h[i+j] = (h[i+j] + x*y) % P
        return h
    I = lambda f: sum(x*inv(i + 1) for i, x in enumerate(f)) % P
    J = lambda f: [0] + [x*inv(i + 1) % P for i, x in enumerate(f)]
    def Js(f): h = J(f); return [sum(h) % P] + [-x % P for x in h[1:]]
    dif = lambda f: [i*x % P for i, x in enumerate(f)][1:]
    def ev(f, x): return sum(co*pow(x, i, P) for i, co in enumerate(f)) % P
    def solve(cols, rhs):
        """random solution of sum x_j cols[j] = rhs, or None"""
        n, k = len(rhs), len(cols); M = [[cols[j][i] for j in range(k)] + [rhs[i]] for i in range(n)]; piv = []; r = 0
        for j in range(k):
            i = next((i for i in range(r, n) if M[i][j] % P), None)
            if i is None: continue
            M[r], M[i] = M[i], M[r]; q = inv(M[r][j]); M[r] = [x*q % P for x in M[r]]
            for i in range(n):
                if i != r and M[i][j]: q = M[i][j]; M[i] = [(x - q*y) % P for x, y in zip(M[i], M[r])]
            piv.append(j); r += 1
        if any(M[i][k] for i in range(r, n)): return None
        x = [rng.randrange(P) for _ in range(k)]
        for i, j in enumerate(piv): x[j] = (M[i][k] - sum(M[i][l]*x[l] for l in range(k) if l not in piv)) % P
        return x
    s1 = [1, P - 1]; s2 = mul(s1, s1); s3 = mul(s2, s1); si = mul(s1, [-d % P, 1]); om = dif(mul(si, si)); si2 = [-x % P for x in mul(si, si)]
    def comb(f, g, L): x, y = L(f), L(g); g = g + [0]*(len(f) - len(g)); f = f + [0]*(len(g) - len(f)); return [(y*u - x*v) % P for u, v in zip(f, g)]
    for att in range(tries):
        el = lambda: rng.randrange(P); n = {1: 0, 4: c, 5: c, 10: d, 11: d, 14: 1}
        for i in (2, 3, 12, 13): n[i] = el()
        if left == 'P': n[6] = n[7] = a
        else: n[6], n[7] = el(), el()
        if right == 'P': n[8] = n[9] = b
        else: n[8], n[9] = el(), el()
        if mid: n[6], n[7], n[8], n[9] = mid; free = [x for x in range(P) if x not in (0, 1, c, d) + tuple(mid)]; n[2], n[3], n[12], n[13] = rng.sample(free, 4)
        groups = [[1], [2], [3], [4, 5]] + ([[6, 7]] if left == 'P' else [[6], [7]]) + ([[8, 9]] if right == 'P' else [[8], [9]]) + [[10, 11], [12], [13], [14]]
        if len({n[g[0]] % P for g in groups}) < len(groups): continue                        # only the predicted coincidences
        V = mul([-b % P, 1], om) if right == 'P' else si2
        pol = {14: [1], 13: s1, 12: s2, 11: comb(s1, s2, lambda f: ev(Js(Js(f)), d)), 10: comb(s2, s3, lambda f: ev(Js(f), d)), 9: om, 8: si2 if right == 'P' else mul([-n[9] % P, 1], om), 7: V,
               6: Js(V) if left == 'P' else mul([-n[7] % P, 1], V)}
        lev = {14: 0, 13: 1, 12: 2, 11: 2, 10: 3, 9: 3, 8: 4, 7: 4, 6: 5, 5: 5, 1: 5, 4: 6, 3: 7, 2: 8}
        F = {r: [I([0]*i + w) for i in range(10 - lev[r])] for r, w in pol.items()}
        F[5] = [pow(c, i, P) for i in range(5)]; F[1] = [1, 0, 0, 0, 0]; F[4] = [pow(c, i + 1, P)*inv(i + 1) % P for i in range(4)]
        F[3] = [pow(c, i + 2, P)*inv((i + 1)*(i + 2)) % P for i in range(3)]; F[2] = [1, n[2]]
        A = [[0]*15 for _ in range(15)]; C = [[0]*15 for _ in range(15)]; bad = None
        for r in range(1, 15):
            N = 9 - lev[r]; C[r][r] = n[r]; fA = [F[r][i+1]*inv(i + 1) % P for i in range(N)]; fC = [(F[r][i+1] - n[r]*F[r][i]) % P for i in range(N)]
            low = [j for j in range(1, r) if lev[j] <= lev[r] + 1]
            for f, M, cols in ((fA, A, low), (fC, C, [j for j in low if not (j == r - 1 and n[j] == n[r])])):
                x = solve([F[j][:N] for j in cols], f) if cols else (None if any(f) else [])
                if x is None: bad = (r, 'A' if M is A else 'C'); break
                for j, y in zip(cols, x): M[r][j] = y
            if bad: break
        if bad:
            fails[bad] = fails.get(bad, 0) + 1; continue
        eta = [F[r][0] for r in range(1, 15)]; R = range(14); A = [x[1:] for x in A[1:]]; C = [x[1:] for x in C[1:]]
        # L C = D L with L unit lower triangular
        L = [[int(i == j) for j in R] for i in R]
        for i in R:
            for j in range(i - 1, -1, -1):
                w = sum(L[i][k]*C[k][j] for k in range(j + 1, i + 1)) % P; dl = (C[i][i] - C[j][j]) % P
                if dl: L[i][j] = w*inv(dl) % P
                else: assert w == 0 and i == j + 1, 'C not semisimple'; L[i][j] = el()              # free inside a double eigenvalue
        # inverse of L
        Li = [[int(i == j) for j in R] for i in R]
        for i in R:
            for j in range(i): Li[i][j] = -sum(L[i][k]*Li[k][j] for k in range(j, i)) % P
        mm = lambda X, Y: [[sum(x[k]*Y[k][j] for k in R) % P for j in R] for x in X]
        assert all(mm(mm(L, C), Li)[i][j] == (n[i+1] % P if i == j else 0) for i in R for j in R)
        h = [sum(x*y for x, y in zip(r_, eta)) % P for r_ in L]
        if not all(h): zero_eta.append([i + 1 for i in R if not h[i]])
        if datum: h = [x or 1 for x in h]; eta = [int(sum(x*y for x, y in zip(r_, eta)) % P != 0) for r_ in L]
        elif not all(h): fails['eta_i=0'] = fails.get('eta_i=0', 0) + 1; continue
        A = mm(mm(L, A), Li); bb = [Li[13][j]*h[j] % P for j in R]; A = [[A[i][j]*inv(h[i])*h[j] % P for j in R] for i in R]
        assert all(A[i][j] == 0 for i in R for j in range(i, 14)) and (datum or [sum(x) % P for x in A] == [n[i] % P for i in range(1, 15)])
        return A, bb, att, [n[i] % P for i in range(1, 15)], eta if datum else [1]*14
    return None
def write(nm, P, T):
    k = 'tableau' if all(T[4]) else 'datum'
    with open(f'{k}_F{P}_{nm}.txt', 'w') as fo:
        fo.write(f'# 14-stage {k} over F_{P}, case {nm} (construct.py): caterpillar conditions through order 10\n')
        for i in range(14): fo.write(f'c {i+1} {T[3][i]}\n'); fo.write(f'eta {i+1} {T[4][i]}\n'); fo.write(f'b {i+1} {T[1][i]}\n')
        for i in range(14):
            for j in range(i): fo.write(f'a {i+1} {j+1} {T[0][i][j]}\n')
if __name__ == '__main__':
    from itertools import permutations
    for nm, P, l, r, kw in [('PP_generic', 563, 'P', 'P', dict(c=100, d=464, a=452, b=112)), ('PP_generic', 251, 'P', 'P', dict(c=237, d=158, a=94, b=15)), ('PP_generic', 73369, 'P', 'P', dict(c=15882, d=57488, a=35813, b=37557)),
                            ('PP_exceptional', 73, 'P', 'P', dict(c=39, d=38, a=54, b=2)), ('PZ', 463, 'P', 'Z', dict(c=193, d=181, a=318)), ('PZ', 1231, 'P', 'Z', dict(c=203, d=989, a=461))]:
        fails, zero_eta = {}, []; T = run(P, l, r, tries=60 if nm[:2] == 'PP' else 20000, **kw)
        print(nm, P, 'tableau after %d attempts' % (T[2] + 1) if T else 'no tableau', '; inconsistent rows:', fails, '; stages with eta_i = 0 in the failures:', sorted({x for z in zero_eta for x in z if sum(x in w for w in zero_eta) == len(zero_eta)}), '(always)', flush=True)
        if not T: T = run(P, l, r, tries=100, datum=True, **kw); print('   datum with eta =', T[4])
        write(nm, P, T)
    fails, zero_eta, P, T = {}, [], 13, None
    for mid in permutations([x for x in range(13) if x not in (0, 1, 4, 10)], 4):
        T = run(13, 'Z', 'Z', 4, 10, mid=mid, tries=3, datum=True)
        if T and all(T[4]): break
        best = T or None
    print('ZZ 13', 'tableau, c_6..c_9 = %s' % (mid,) if T and all(T[4]) else 'no tableau', fails)
    if T: write('ZZ', 13, T)
