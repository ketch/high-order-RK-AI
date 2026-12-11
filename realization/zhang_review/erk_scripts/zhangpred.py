"""Test predictions of Zhang's aligned (5,7) theorems on a 19-stage tableau.
f_g via pure generators (normalized same-size differences); E_g dims; W = Ann(E_6) invariance; terminal model."""
import sys, mpmath as mp
mp.mp.dps = 90
f, S, JM = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
A = mp.zeros(S, S); b = [mp.mpf(0)]*S
for l in open(f):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = mp.mpf(w[3])
    elif w[0] == 'b': b[int(w[1])-1] = mp.mpf(w[2])
trees = [(1, ())]
def ms(total, minid):
    if total == 0: yield (); return
    for tid in range(minid, len(trees)):
        if trees[tid][0] > total: continue
        for r in ms(total-trees[tid][0], tid): yield (tid,) + r
for n in range(2, JM+2): trees.extend([(n, m) for m in ms(n-1, 0)])
phi, aphi, gam = [], [], []
for n, ch in trees:
    v = [mp.mpf(1)]*S; g = n if ch else 1
    for c_ in ch: v = [x*y for x, y in zip(v, aphi[c_])]; g *= gam[c_]
    phi.append(v); gam.append(g); aphi.append([sum(A[i, j]*v[j] for j in range(i)) for i in range(S)])
c = [sum(A[i, j] for j in range(S)) for i in range(S)]
def gram_rank(vecs):
    G = mp.zeros(S, S)
    for v in vecs:
        for i in range(S):
            if v[i] == 0: continue
            for j in range(S): G[i, j] += v[i]*v[j]
    ev = sorted([abs(x) for x in mp.eigsy(G)[0]], reverse=True)
    r = sum(1 for x in ev if x > mp.mpf(10)**-60*ev[0])
    return r, ev
# normalized vectors: model of Phi(t) is (|t|/gamma) x^{|t|-1}; normalize to x^{|t|-1}
nv = [[x*gam[k]/trees[k][0] for x in phi[k]] for k in range(len(trees))]
ref = {}
for k, (n, ch) in enumerate(trees): ref.setdefault(n, k)
for g in range(0, JM+1):
    Evecs = [phi[k] for k, (n, ch) in enumerate(trees) if n <= g+1]
    Pvecs = [[x-y for x, y in zip(nv[k], nv[ref[n]])] for k, (n, ch) in enumerate(trees) if n <= g+1 and k != ref[n]]
    e, _ = gram_rank(Evecs); fg = gram_rank(Pvecs)[0] if Pvecs else 0
    print(f'grade {g}: dim E = {e}, f = {fg}, f+13-g = {fg+13-g}')
# W = Ann(E_6): left null space of E_6 vectors; test W C subset W
E6 = [phi[k] for k, (n, ch) in enumerate(trees) if n <= 7]
M = mp.matrix(E6)  # rows = vectors
U, s, V = mp.svd_r(M, full_matrices=True)
r = sum(1 for x in s if abs(x) > mp.mpf(10)**-60*abs(s[0]))
W = [[V[k, i] for i in range(S)] for k in range(r, S)]
print('dim W = Ann(E_6) =', len(W))
WC = [[w[i]*c[i] for i in range(S)] for w in W]
def resid(Bs, v):
    rr = v[:]
    # project out span of Bs (orthonormal rows of V)
    for q in Bs:
        d = sum(a*b_ for a, b_ in zip(q, rr)); rr = [a-d*b_ for a, b_ in zip(rr, q)]
    return mp.sqrt(sum(x*x for x in rr))
print('W C in W? max residual:', mp.nstr(max(resid(W, v) for v in WC), 3))
WCs = W + WC
print('dim(W + WC) =', gram_rank(WCs)[0])
# terminal model: 42 b_19 F(c) - e_19 in F_6 ?
Fpoly = lambda x: x*(132*x**5-330*x**4+300*x**3-120*x**2+20*x-1)
z = [42*b[S-1]*Fpoly(ci) for ci in c]; z[S-1] -= 1
P6 = [[x-y for x, y in zip(nv[k], nv[ref[n]])] for k, (n, ch) in enumerate(trees) if n <= 7 and k != ref[n]]
r0 = gram_rank(P6)[0]; r1 = gram_rank(P6+[z])[0]
print('42 b_19 F(c) - e_19 in F_6:', r0 == r1, (r0, r1), ' b_19 =', mp.nstr(b[S-1], 8), ' 1/42 =', mp.nstr(mp.mpf(1)/42, 8))
print('bA_18 = b_18 (1-c_18) =', mp.nstr(b[S-2]*(1-c[S-2]), 6), '  c_19 =', mp.nstr(c[S-1], 10))
