# chains.py P: Section 3 of the proof (pivots), functionals only, all values of all nodes modulo the prime P (P > 20).
# A row r of order k ending at a non-pivot m satisfies rA = al*(last row) after a subtraction, r(C-y) = combination of the earlier rows.
# extend() lists ALL solutions for the moments, for every node y; the only exclusions are (K0) and (D): if y is the node of the stage where the
# last occurring row ends, the combination cannot contain that row.  For order 8 the row must also kill K.
import sys
from math import factorial as fac
from stages_null import null
P=int(sys.argv[1]); K=[0,1,-35,385,-1925,5005,-7007,5005,-1430]; inv=lambda x:pow(x,-1,P)
def extend(rows,deg,useK):
    # rows: list of (node or None, [nu_1..]) with moments known up to degree deg-1 at least; the last one is the top row
    out=[]; m=len(rows); top=rows[-1][1]
    for al in (0,1):
        for y in range(P):
            # unknowns: coef_0..coef_(m-1), nu_1, 1
            E=[]
            for j in range(1,deg):
                r=[-R[1][j-1]%P for R in rows]+[0,0]; r[m+1]=(j+1)*al*top[j-1]%P
                if j==1: r[m]=-y%P
                else: r[m+1]=(r[m+1]-y*al*top[j-2])%P
                E.append(r)
            if useK=='KK':                                              # scaled time (c_4 = 1), K known only up to scaling: use only that al = 0 gives nu_1 = 0
                if al==0: E.append([0]*m+[1,0])
            elif useK: E.append([0]*m+[K[1],sum(K[j]*fac(j)*al*top[j-2] for j in range(2,deg+1))%P])
            if rows[-1][0]==y: E.append([int(i==m-1) for i in range(m+2)])      # (D) for the top row, as a linear equation
            for v in affine(E,m+2):
                co=v[:m]
                if al==0 and not any(co): continue                       # (K0)
                last=max([i for i in range(m) if co[i]],default=None)
                if last is not None and rows[last][0]==y: continue       # (D)
                out.append((al,y,tuple(co),[v[m]]+[al*top[j-2]%P for j in range(2,deg+1)]))
    return out
FAM=[0]
def affine(E,n):       # all solutions with last coordinate 1 (a one-parameter family is listed completely; more parameters do not occur)
    B=null(E,n,P); S=next((b for b in B if b[-1]),None)
    if S is None: return []
    iv=inv(S[-1]); s=[x*iv%P for x in S]; gen=[b if not b[-1] else [(x*inv(b[-1])-y)%P for x,y in zip(b,s)] for b in B if b is not S]
    assert len(gen)<=1
    if not gen: return [s]
    FAM[0]+=1; return [[(x+c*y)%P for x,y in zip(s,gen[0])] for c in range(P)]
s_=lambda x:x if x<=P//2 else x-P
val=lambda w,d:[pow(w,j,P)*inv(fac(j))%P for j in range(1,d+1)]; integ=lambda w,d,i:[pow(w,j+i,P)*inv(fac(j+i))%P for j in range(1,d+1)]
print('P =',P)
# 3.2 (a) and 3.4, ze_7 = 11: rho = integral, f = value at w, both nodes w
n1=sum(len(extend([(w,integ(w,6,1)),(w,val(w,7))],7,False)) for w in range(1,P)); n2=sum(len(extend([(w,val(w,7))],8,True)) for w in range(1,P))
print('3.2(a): stage 11 not a pivot of F_7:',n1,' | 3.4, ze_7 = 11: stage 12 not a pivot of F_8:',n2)
# 3.3: w_1..w_4 with no two neighbors 0; r_7 has the node x
sol=[]
for x in range(P):
    for th in range(P):
        E=[[0]*5 for _ in range(4)]                                     # unknowns w_0..w_4: (j+1-th)w_j = x w_(j-1), j = 1..4
        for j in range(1,5): E[j-1][j]=(j+1-th)%P; E[j-1][j-1]=-x%P
        B=null(E,5,P); assert len(B)<=2
        for g in ([B[0]] if len(B)==1 else [[(p+c*q)%P for p,q in zip(*B)] for c in range(P)]+[B[1]] if B else []):
            w=g[1:]
            if any(not w[i] and not w[i+1] for i in range(3)): continue
            r6=(None,w); r7=(x,[g[0]]+w); R=extend([r6,r7],5,False); sol+=[(s_(x),s_(th),s_(y),al,co,r,w) for al,y,co,r in R]
print('3.3: solutions for r_8:',len(sol),'; all have c_8 = c_7 = x != 0, th = -1, al = 1, r_8(C-x) = 0:',all(a==c and a and b==-1 and al==1 and not any(co) for a,b,c,al,co,_,_ in sol),'; number of x:',len({s[0] for s in sol}))
n3=n4=0
for x in range(1,P):
    n3+=len(extend([(x,integ(x,5,1)),(x,val(x,6))],6,False)); n4+=len(extend([(x,val(x,6))],7,False))
print('     stage 9 not a pivot of F_6:',n3,' stage 10 not a pivot of F_7:',n4)
# 3.2 (b): rho kills Q_2(q)
def chain_b(name,rho):
    for a,y,co,f in extend([(None,rho)],7,False):
        if a==0 and f[0]!=1: continue                                   # f acts as a multiple of e_1; scale it
        G=extend([(y,f)],8,'KK'); G2=[(g[:2],len(extend([(y,f),(g[1],g[3])],8,'KK'))) for g in G]
        chain_b.t[name].append((a,s_(y),[s_(c) for c in co],len(G),[(s_(g[1]),n) for g,n in G2]))
chain_b.t={'I':[],'II':[]}
chain_b('I',[1,0,0,0,0,0]); T=chain_b.t['I']
print('3.2(b) opening I: rows f:',len(T),'; with al = 1 and a row g_11:',sum(1 for x in T if x[0]==1 and x[3]),'; with al = 0 and g_11:',sum(1 for x in T if x[0]==0 and x[3]),', nodes c_11:',{g[0] for x in T for g in x[4]},', rows g_12:',sum(g[1] for x in T for g in x[4]))
for k in range(2,P):
    if (18*k**3-39*k*k+25*k-3)%P: continue
    h=inv(2); q=[0,(-k*h)%P,(h+k+k*h)%P,(-1-h-k)%P,1]                  # t(t-1)(t-1/2)(t-k)
    Jp=lambda f:[0]+[c*inv(i+1)%P for i,c in enumerate(f)]; pad=lambda f:(f+[0]*7)[:7]; tt=lambda f:[0]+f
    assert sum(q)%P==0 and sum(c*pow(k,i,P) for i,c in enumerate(q))%P==0
    Q=[q,tt(q),tt(tt(q)),Jp(q),tt(Jp(q)),Jp(Jp(q))]; B=null([pad(f)[1:] for f in Q],6,P); assert len(B)==1
    rho=[B[0][j-1]*inv(fac(j))%P for j in range(1,7)]
    chain_b.t['II']=[]; chain_b('II',rho); print('3.2(b) opening II, k =',k,': rows f (al, c_10, th, number of g_11):',[x[:4] for x in chain_b.t['II']])
# 3.4, ze_7 = 10
res={}; n12=0
for xi in range(P):
    for th in range(P):
        E=[[0]*8 for _ in range(8)]
        for j in range(1,8): E[j-1][j]=(j+1-th)%P; E[j-1][j-1]=-xi%P
        E[7]=[K[j]*fac(j)%P for j in range(1,9)]                       # f12(K) = 0, nu_j(f12) = a_(j-1)
        B=null(E,8,P)
        if not B: continue
        assert len(B)==1; a=B[0]
        if not any(a[1:]): continue                                     # psi is not 0
        n12+=1; i=next(j for j in range(8) if a[j]); R=[(None,a[1:]),(xi,a)]; S=extend(R,8,True)
        for s in S:
            Kx=sum(c*pow(xi,j,P) for j,c in enumerate(K))%P; IK=sum(c*pow(xi,j+1,P)*inv(j+1) for j,c in enumerate(K))%P
            n14=len(extend(R+[(s[1],s[3])],8,True)); key=('i=%d'%i,'th=%d'%s_(th),'al=%d'%s[0],'y=%s'%('xi' if s[1]==xi else s_(s[1])),'(nu,mu)=%s'%([s_(c) for c in s[2]],),'K(xi)=0=JK(xi)' if Kx==IK==0 else '','rows f14: %d'%n14); res.setdefault(key,[]).append(s_(xi))
print('3.4, ze_7 = 10: pairs (psi,f12):',n12,'; those with a row f13:')
for key,v in res.items(): print('    ',key,'xi in',v)
print('one-parameter families listed completely:',FAM[0])
