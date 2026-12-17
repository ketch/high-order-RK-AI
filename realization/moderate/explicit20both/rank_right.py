"""rank_right.py: dimension of the family of U(9) after 20' for the special right end, by the rank of a Jacobian [N].
Parameters: node and functional (coordinates in the admissible space, one coordinate fixed for the scale) of 16'..20', a forced
repeated node kept equal to its partner, the five hidden parameters of the opening, and the unit dR of the right end."""
import sys
from right20 import *
D = load(); H0 = [mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]
base = [(o, mpf(y), [mpf(t) for t in f]) for o, y, f in D['stages']]
# base point: admissible bases and coordinates
S, W, _ = build(D, H0, stages=[])
info = []
for o, y, nu in base:
    y = next((c for c in S.c if abs(c-y) < mpf(10)**-50), y); B, same = admissible(S, o, y); a = coords(nu, B)
    Bp, _ = admissible(S, o, y+mpf(10)**-12) if not same else (None, None)
    info.append((o, y, len(B), same, None if Bp is None else len(Bp))); print("stage order", o, "node", mp.nstr(y, 10), "dim admissible", len(B), "same-node stages", same, "dim at a moved node", None if Bp is None else len(Bp))
    S.stage(y, o, nu)
print("u_j after 20':", {j: len(S.U(j)) for j in range(6, 12)})
# parametrization
fix = []      # index of the coordinate fixed to 1 (scale) per stage
S, W, _ = build(D, H0, stages=[]); A0 = []
for o, y, nu in base:
    y = next((c for c in S.c if abs(c-y) < mpf(10)**-50), y); B, same = admissible(S, o, y); a = coords(nu, B); k = max(range(len(a)), key=lambda i: abs(a[i])); fix.append(k); A0.append([t/a[k] for t in a]); S.stage(y, o, nu)
def unpack(p):
    i = 0; out = []
    for s_, (o, y, nu) in enumerate(base):
        free_node = info[s_][3] == [] and info[s_][4] == info[s_][2]
        if free_node: yy = p[i]; i += 1
        else: yy = None
        a = []
        for k in range(len(A0[s_])):
            if k == fix[s_]: a.append(mpf(1))
            else: a.append(p[i]); i += 1
        out.append((o, yy, a))
    h = p[i:i+5]; dR = p[i+5]; return out, h, dR
def p0():
    p = []
    for s_, (o, y, nu) in enumerate(base):
        if info[s_][3] == [] and info[s_][4] == info[s_][2]: p.append(y)
        p += [t for k, t in enumerate(A0[s_]) if k != fix[s_]]
    return p + H0 + [mpf(1)]
def F(p):
    st, h, dR = unpack(p); S, W, _ = build(D, h, stages=[]); nodes = []
    for s_, (o, yy, a) in enumerate(st):
        y = yy if yy is not None else next(c for c in S.c if abs(c-base[s_][1]) < mpf(10)**-8)        # forced node: the earlier equal node
        B, same = admissible(S, o, y); nu = [mp.fsum(a[k]*B[k][d] for k in range(len(B))) for d in range(o+1)]; S.stage(y, o, nu)
    return u9proj(S, dR)
P = p0(); n = len(P); print("parameters", n, "(5 hidden, 1 unit)"); f0 = F(P); e = mpf(10)**-30
Jc = []
for i in range(n):
    q = list(P); q[i] += e; fp = F(q); q[i] -= 2*e; fm = F(q); Jc.append([(a-b)/(2*e) for a, b in zip(fp, fm)])
M = mp.matrix(Jc).T; sv = mp.svd_r(M, compute_uv=False); print("singular values", [mp.nstr(s, 3) for s in sv])
