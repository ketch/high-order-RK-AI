"""Adaptation of Sections 4-5 to order 8 (levels 3+4=7) on the exact Cooper-Verner (8,11) method modulo a prime: dim F_3 = 2 for it and its reflection.
Row v in T_3 on stages 1..r, column x in E_3 on stages r+1..11.  Every adapted statement is tested; all must hold on a real method."""
from steps import *
P=2**61-1
while True:
    P-=2
    if P%4==3 and mp.libmp.isprime(P) and sqrt_mod(21,P): break
K=Mod(P); A,b=cooper_verner(sqrt_mod(21,P),lambda n,d:K.conv(Q(n,d))); n=11
C=[[K.red(sum(K.conv(q) for q in A[i])) if i==j else 0 for j in range(n)] for i in range(n)]
D=Datum(K,[[K.conv(q) for q in r] for r in A],C,[1]*n,[K.conv(q) for q in b]); R=D.reflected(); z=K.iszero
r,x,g,_=support_low(D,3); r2,v,oms,_=support_low(R,3); om=refl(K,oms); gs=refl(K,g); last=n+1-r2
print('cut: row on 1..%d, column on %d..11'%(last,r)); assert last<r
print('dim T_4 + dim F_3 =',len(R.E[4])+len(D.F[3]),' dim E_4 + dim F\'_3 =',len(D.E[4])+len(R.F[3]),'(11 = full annihilator)')
assert z(intg(K,pmul(K,om,g))) and z(intg(K,pmul(K,[0,1],pmul(K,om,g)))); print('<om g> = <t om g> = 0: holds')
def Gsp(X,r): return [[K.conv(0)]+h for h in null(K,[X.mom(u,3) for u in X.R(3,r)],3)]
for nm,X,w,far,other,ofar in (('left',D,om,last,g,r),('right',R,gs,n+1-r,oms,n+1-last)):
    G=Gsp(X,far-1); cr=X.node[far-1]
    ok=all(z(intg(K,pmul(K,w,J(K,h)))) and z(intg(K,pmul(K,pmul(K,[-cr,1],w),h))) for h in G)
    (p,)=X.R(3,4); m=X.mom(p,3); Gm=Gsp(X,4)
    print(f'{nm}: partner on stages 1..{far}; rows on 2..{far-1} killing F_3: {len(X.R(3,far-1))}, common kernel in tP_2 of dimension {len(G)}; pairings vanish: {ok}; moments of p zero? {[z(q) for q in m]}; far weight killed by p: {z(sum(q*h for q,h in zip(m,other[1:4])))}; c_3=c_4: {z(X.node[2]-X.node[3])}')
    assert ok
