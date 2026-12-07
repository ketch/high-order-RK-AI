"""Remark in order8/PROOF.md, Section 6: with c_4 = c_5 but th free on both sides (q = 4, m = 0), om and g with <om g> = <t om g> = <om Jg> = 0 exist in a one-dimensional family; with th = 0 on
both sides there are none.  Tested by counting points over F_P (about P points per component of dimension 1 defined over F_P).   Run: python3 relaxed.py"""
from own import Field
for P in (211, 307, 401):
    F = Field(P); inv = [0] + [pow(x, -1, P) for x in range(1, P)]
    G = [[(inv[i + j + 2] - inv[i + j + 3]) % P for j in range(3)] for i in range(4)]             # <t^(i+1) (1-t) t^j>
    side = []
    for c in range(1, P):
        for h in range(P):
            M = [(2 - h)*(3 - h)*(4 - h), 2*c*(3 - h)*(4 - h), 6*c*c*(4 - h), 24*c**3]
            r = F.solve([g + [x % P] for g, x in zip(G, M)], 3)
            if r: k = r[0]; side.append((c, h, [k[0], k[1] - k[0], k[2] - k[1], -k[2]]))          # om = (1-t) kap
    # pairings with g(t) = om2(1-t): <t^i (1-t)^j> = i! j!/(i+j+1)!
    f = [1]
    for k in range(1, 12): f.append(f[-1]*k)
    be = lambda i, j: f[i]*f[j]*inv[f[i + j + 1] % P] % P
    B0 = [[be(i, j) for j in range(4)] for i in range(4)]; B1 = [[be(i + 1, j) for j in range(4)] for i in range(4)]
    # <t^i J((1-t)^j)> = <(J* t^i)(1-t)^j> = (<(1-t)^j> - <t^(i+1)(1-t)^j>)/(i+1)
    B2 = [[(be(0, j) - be(i + 1, j))*inv[i + 1] % P for j in range(4)] for i in range(4)]
    n = n1 = n00 = 0
    for c, h, o in side:
        V = [[sum(o[i]*B[i][j] for i in range(4)) % P for j in range(4)] for B in (B0, B1, B2)]
        for d, e, g in side:
            if all((v[0]*g[0] + v[1]*g[1] + v[2]*g[2] + v[3]*g[3]) % P == 0 for v in V): n += 1; n1 += (h == 0) != (e == 0); n00 += h == 0 == e
    print(f'P={P}: one-sided solutions (c,th) {len(side)}; pairs {n} (= {n/P:.2f} P); th = 0 on exactly one side: {n1}; on both sides: {n00}', flush=True); assert n00 == 0
