"""Own exhaustive test modulo P [M] of growth12, Lemma 4, and of the exceptional psi in Sections 3 (k = 9) and 4.5 (k = 7).
Unknown: psi on t..t^k, chi on t..t^k, numbers h, mu', w, a1, a2 with (rho = 1)
  chi(t^(n+1)) = (n+1) psi(t^n),  psi(t^(n+1)) = h psi(t^n)+mu' psi(t^(n+1))/(n+1),  chi(t^(n+1)) = w chi(t^n)+a1 psi(t^n)+a2 psi(t^(n+1))/(n+1),  1 <= n <= k-1,
psi, psi A, chi independent on V_(k-1) (faithful), and (D): w = h implies a1 = 0.  For h != 0 scale h = 1.  All h, mu', w, and all psi up to a factor, chi(t), a1, a2.
A solution is "excluded" if chi has order >= k+1: (k+1) psi(t^k) = chi(t^(k+1) by C) = (w chi+a1 psi+a2 psi A)(t^k) with psi A(t^k) = psi(t^(k+1))/(k+1) -> here a2 must be 0, see below.
For k = 7 a solution that is not excluded is tested against v0: is there v0 in V_5 with dim Q_2(v0) = 6 that psi kills with Q_2(v0)?"""
import sys, itertools
P = int(sys.argv[1]); k = int(sys.argv[2]); inv = [0]+[pow(i, P-2, P) for i in range(1, P)]
def null(M, n):
    M = [[v % P for v in r] for r in M]; piv = []; r = 0
    for c in range(n):
        j = next((i for i in range(r, len(M)) if M[i][c]), None)
        if j is None: continue
        M[r], M[j] = M[j], M[r]; f = inv[M[r][c]]; M[r] = [v*f % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]: f = M[i][c]; M[i] = [(a-f*b) % P for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    out = []
    for c in range(n):
        if c not in piv:
            v = [0]*n; v[c] = 1
            for i, p in enumerate(piv): v[p] = -M[i][c] % P
            out.append(v)
    return out
rank = lambda M: len(M[0])-len(null(M, len(M[0])))
def lines(B):                                  # all vectors of <B> up to a factor
    for c in itertools.product(range(P), repeat=len(B)):
        f = next((v for v in c if v), 0)
        if f == 1: yield [sum(a*b[i] for a, b in zip(c, B)) % P for i in range(len(B[0]))]
def v0_exists(psi):                            # psi = list index 1..7
    J = lambda f: [0]+[f[i]*inv[i+1] % P for i in range(7)]; T = lambda f: [0]+f[:-1]
    ev = lambda f: sum(psi[i]*f[i] for i in range(1, 8)) % P
    words = lambda f: [f, T(f), T(T(f)), J(f), T(J(f)), J(J(f))]
    e = [[1 if i == j else 0 for i in range(8)] for j in range(1, 6)]; M = [[ev(words(b)[w]) for b in e] for w in range(6)]
    for c in lines(null(M, 5)) if null(M, 5) else []:
        f = [0]+c+[0, 0]
        if rank(words(f)) == 6: return True
    return False
cnt = dict(total=0, order=0, v0=0, left=0); kinds = {}
for h in (1, 0):
    for mu in range(P):
        B = null([[(h*(i == n)+(mu*inv[n+1]-1)*(i == n+1)) % P for i in range(1, k+1)] for n in range(1, k)], k)
        for ps in (lines(B) if B else []):
            psi = [0]+ps; psA = [0]+[psi[n+1]*inv[n+1] % P for n in range(1, k)]
            j0 = min(n for n in range(1, k+1) if psi[n])
            for w in range(P):                 # unknown chi(t), a1, a2, homogeneous coordinate
                E = []
                for n in range(1, k):
                    r = [0, psi[n], psA[n], -(n+1)*psi[n]]
                    if n == 1: r[0] = w
                    else: r[3] += w*n*psi[n-1]
                    E.append(r)
                S = null(E, 4); S = [s for s in S]
                if not any(s[3] for s in S): continue
                free = [s for s in S if s[3] == 0]; s0 = next(s for s in S if s[3]); f = inv[s0[3]]; s0 = [v*f % P for v in s0]
                for c in itertools.product(range(P), repeat=len(free)):
                    u, a1, a2 = [(s0[i]+sum(q*s[i] for q, s in zip(c, free))) % P for i in range(3)]
                    if w == h and a1: continue                                                              # (D)
                    chi = [0, u]+[n*psi[n-1] % P for n in range(2, k+1)]
                    if rank([psi[1:k], psA[1:k], chi[1:k]]) < 3: continue                                  # faithful on V_(k-1)
                    cnt['total'] += 1
                    if a2 == 0 and ((k+1)*psi[k]-w*chi[k]-a1*psi[k]) % P == 0: cnt['order'] += 1; continue   # (M9)
                    kinds[(h, j0 if h else [n for n in range(1, k+1) if psi[n]][-1])] = kinds.get((h, j0 if h else [n for n in range(1, k+1) if psi[n]][-1]), 0)+1
                    if k == 7 and not v0_exists(psi): cnt['v0'] += 1; continue
                    cnt['left'] += 1
print(f'P = {P}, k = {k}: solutions {cnt["total"]}, chi of order >= k+1: {cnt["order"]}, excluded by v0 (k = 7 only): {cnt["v0"]}, LEFT: {cnt["left"]};  not excluded by the order, by (h, first or last index): {kinds}')
