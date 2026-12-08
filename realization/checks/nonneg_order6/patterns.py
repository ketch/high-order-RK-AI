"""Proposition 11, completeness. All 7! orders of the stages o, eps, mu, nu (R) and x1, x2, x3 (U_0) after stage 2 are tested with rules that are proved in CHECK.md.
Units: eps = 1. Known: x1 >= 3/2, x2 > 9x1/4 >= 27/8, 2 < mu < x2 < nu, and nu is before x3. Run: python3 patterns.py"""
from fractions import Fraction as F
from itertools import permutations
INF=F(10**9); H=F(3,2); LOW=dict(mu=F(2),nu=F(27,8),x2=F(27,8),x3=F(27,8)); R=('eps','mu','nu'); U=('x1','x2','x3')
left={}; reasons={}
def rule(s):
    pos={k:i for i,k in enumerate(s)}; W=[k for k in s if k!='o']
    if W[0]!='eps': return 'first stage of N2 has node eps'
    if pos['nu']>pos['x3']: return 'nu before x3'
    if pos['mu']<pos['o']: return 'mu uses o'                                   # trivial for o = 3
    if any(all(pos[u]<pos[r] for u in U) for r in R): return 'every stage of R is used by U_0'
    o3=pos['o']==0; ub={}; g=None
    for i,k in enumerate(s):
        before=[ub[j] for j in s[:i] if j!='o']; mW=max(before,default=F(0))
        if k=='o': g=F(1) if o3 else H*mW; continue                             # o = 3: g <= eps;  o > 3: effective nodes 2/3, W
        if k=='eps': ub[k]=F(1); continue
        if k in U:
            ub[k]=H*mW
            if len(before)==1 and k!='x1': return 'a stage of U_0 after eps only is x1'
        elif o3: ub[k]=H*max(F(4,3),mW)
        elif k=='nu': ub[k]=H*max(g if g is not None else F(2,3),mW)               # y_nu < 0, theta < 0: the part of S1 has mean <= g
        else: ub[k]=INF
        if k in LOW and ub[k]<=LOW[k]: return 'upper bound for %s'%k
    if pos['x1']==pos['o']+1 and not o3 and pos['o']==1: return 'exchange o and x1 (same method)'
    return None
for s in permutations(('o',)+R+U):
    r=rule(s)
    if r is None:
        t=' '.join('U' if k in U else ('f' if k=='eps' else k) for k in s); left.setdefault(t,[]).append(' '.join(k for k in s if k in U))
    else: reasons[r]=reasons.get(r,0)+1
for t,v in sorted(left.items()): print('2',t,'   nodes of U_0 in order:',v)
print(len(left),'orders;',sum(map(len,left.values())),'with the nodes of U_0 assigned;  excluded:',reasons)
