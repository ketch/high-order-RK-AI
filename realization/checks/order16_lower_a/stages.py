# stages.py SEED SECONDS: tests of Lemma 3, Lemma 8, Proposition 5 (Steps 1-4) and Lemma 10 modulo a prime.
# The stages are built one after another. The equations Zx = 0, ZAx = 0, ... and the relations are linear in the new row of A and in the new
# entries of the columns, once the earlier stages are known. So every solution can be reached, and random ones are drawn from the solution space.
# The programs know nothing about the case distinctions in the proof. Each test has controls in which one hypothesis is dropped.
import sys,random,time
from collections import Counter
random.seed(int(sys.argv[1])); TL=float(sys.argv[2]); P=10007
def null(M,n,P):
    M=[r[:] for r in M]; piv=[]; i=0
    for c in range(n):
        p=next((r for r in range(i,len(M)) if M[r][c]%P),None)
        if p is None: continue
        M[i],M[p]=M[p],M[i]; iv=pow(M[i][c],-1,P); M[i]=[x*iv%P for x in M[i]]
        for r in range(len(M)):
            if r!=i and M[r][c]: f=M[r][c]; M[r]=[(x-f*y)%P for x,y in zip(M[r],M[i])]
        piv.append(c); i+=1
        if i==len(M): break
    fr=[c for c in range(n) if c not in piv]; B=[]
    for c in fr:
        v=[0]*n; v[c]=1
        for r,q in enumerate(piv): v[q]=-M[r][c]%P
        B.append(v)
    return B
def rank(M,P): return (len(M[0])-len(null(M,len(M[0]),P))) if M and M[0] else 0
def draw(B,n,P):
    v=[0]*n
    if not B: return v
    S=B if random.random()<.6 else random.sample(B,random.randint(1,len(B)))      # sparse draws reach special positions
    for b in S:
        f=random.randrange(P); v=[(x+f*y)%P for x,y in zip(v,b)]
    return v
class Chain:     # m columns x (a vector x_j in K^m at stage j); keeps Ax, A^2x, ACx at all stages
    def __init__(s,m,P): s.m=m; s.P=P; s.c=[]; s.x=[]; s.a1=[]; s.a2=[]; s.ac=[]; s.A=[]
    def step(s,c,conds,M0=None,M1=None,rel=None):
        # unknowns: row entries a_0..a_(j-1), then x_j (m entries). M0,M1: (c+M0)x+M1 Ax = 0.  rel = (a(c),b(c),g): a x+b Ax+g A^2x = 0 (m = 1)
        P,m,j=s.P,s.m,len(s.c); n=j+m; E=[]
        for i in range(m):
            if 'Z' in conds:  E.append([(s.a1[l][i]+(s.c[l]-c)*s.x[l][i])%P for l in range(j)]+[0]*m)
            if 'ZA' in conds: E.append([(s.a2[l][i]+(s.c[l]-c)*s.a1[l][i])%P for l in range(j)]+[0]*m)
            if 'ZC' in conds: E.append([(s.ac[l][i]+(s.c[l]-c)*s.c[l]*s.x[l][i])%P for l in range(j)]+[0]*m)
            if M0 is not None: E.append([sum(M1[i][h]*s.x[l][h] for h in range(m))%P for l in range(j)]+[((c if h==i else 0)+M0[i][h])%P for h in range(m)])
            if rel: E.append([(rel[1]*s.x[l][i]+rel[2]*s.a1[l][i])%P for l in range(j)]+[rel[0] if h==i else 0 for h in range(m)])
        v=draw(null(E,n,P) if E else [[int(a==b) for b in range(n)] for a in range(n)],n,P); r=v[:j]
        s.A.append(r); s.x.append(v[j:]); s.a1.append([sum(r[l]*s.x[l][i] for l in range(j))%P for i in range(m)])
        s.a2.append([sum(r[l]*s.a1[l][i] for l in range(j))%P for i in range(m)]); s.ac.append([sum(r[l]*s.c[l]*s.x[l][i] for l in range(j))%P for i in range(m)]); s.c.append(c)
nz=lambda V: any(any(x) for x in V)
def timed(T):
    t0=time.time()
    while time.time()-t0<T: yield
# --- Lemma 3, case a1 != 0: the algebraic statement is "then A^2x = 0" ---------------------------------------------------------------
def lemma3(conds,T):
    n=hit=ax=0
    for _ in timed(T):
        z=random.randrange(1,P); a2=random.choice([0,1,1,1]); a1=(-a2*z)%P if a2 else random.randrange(1,P); b0=random.randrange(1,P)
        b1=random.choice([-b0*pow(z,-1,P)%P,random.randrange(P)]); g=random.choice([0,random.randrange(P),(b1-2*a2)%P])
        S=Chain(1,P); other=random.randrange(P)
        for j in range(8):
            c=random.choice([0,z,z,other,random.randrange(P)]); S.step(c,conds,rel=((a2*c*c+a1*c)%P,(b1*c+b0)%P,g))
        n+=1; ax+=nz(S.a1); hit+=nz(S.a2)
    return n,ax,hit
print('Lemma 3, a1 != 0 (relation, 8 stages): samples, with Ax != 0, with A^2x != 0')
for conds in (('Z','ZA','ZC'),('Z','ZA'),('Z','ZC'),('ZA','ZC')): print('   conditions',conds,lemma3(conds,TL))
# --- Lemma 3, a1 = 0, and (Mo) ---------------------------------------------------------------------------------------------------------
def mono(T):
    n=bad=bad2=0
    for _ in timed(T):
        la=random.randrange(1,P); S=Chain(1,P)
        for j in range(8): S.step(random.choice([0,0,1,random.randrange(P)]),('Z',),M0=[[0]],M1=[[-la%P]])
        n+=1; bad+=any(c and x[0] for c,x in zip(S.c,S.x))                       # Cx must be 0
        m,m2=random.sample(range(3,9),2); S=Chain(1,P)
        for j in range(8):
            c=random.choice([0,0,1,random.randrange(P)]); S.step(c,('Z','ZA','ZC'),rel=(c*c%P,(-(m+m2-1)*c)%P,m*m2))
        y=[(c*x[0]-(m-1)*o[0])%P for c,x,o in zip(S.c,S.x,S.a1)]; bad2+=any(c and v for c,v in zip(S.c,y))   # Cy must be 0
    return n,bad,bad2
print('(Mo) and Lemma 3, a1 = 0: samples, violations, violations',mono(TL))
# --- Lemma 8 -----------------------------------------------------------------------------------------------------------------------------
def lemma8(conds,T,diag=True):
    n=hit=ax=0
    for _ in timed(T):
        z=random.randrange(P); z1=random.choice([z,random.randrange(P)]); M0=[[-z%P,0 if diag else 1],[0,-z1%P]]
        M1=[[random.choice([0,0,1,random.randrange(P)]) for _ in 'ab'] for _ in 'ab']; S=Chain(2,P)
        for j in range(8): S.step(random.choice([z,z1,z,z1,random.randrange(P)]),conds,M0=M0,M1=M1)
        n+=1; ax+=nz(S.a1); hit+=nz(S.a2)
    return n,ax,hit
print('Lemma 8 (8 stages): samples, with AW != 0, with A^2W != 0')
for conds in (('Z','ZA'),('Z',),('ZA',)): print('   conditions',conds,lemma8(conds,TL))
print('   M0 not diagonalizable, conditions (Z, ZA)',lemma8(('Z','ZA'),TL,False))
# --- Proposition 5 ----------------------------------------------------------------------------------------------------------------------
def lead(M,P): return all(rank([r for r in M[:i]],P)==i for i in range(1,len(M)+1))
def prop5(T,nil=False,dims=True):
    out=Counter(); step4=Counter()
    for _ in timed(T):
        q=random.choice([11,13,101]); z=0 if nil else random.randrange(1,q); M0=[[-z%q,1 if nil else 0],[0,0]]         # basis u_z, u_0
        m0z=random.randrange(1,q); m00=random.randrange(0 if nil else 1,q); M1=[[random.choice([0,0,random.randrange(q)]),random.choice([0,random.randrange(q)])],[m0z,m00]]
        S=Chain(2,q)
        for j in range(3): S.step(random.choice([z,0,random.randrange(q)]),('Z',),M0=M0,M1=M1)
        X=[S.x[j]+S.a1[j] for j in range(3)]
        if dims and not lead(X,q): continue
        if not dims and not all(any(r) for r in X): continue
        out['{z,z,0}' if sorted(S.c)==sorted([z,z,0]) else 'other']+=1
        if nz(S.a1[:2]): continue                                  # Step 4 is done in the order with a_(15,14) = 0
        S.step(random.choice([z,0,random.randrange(q)]),('Z',),M0=M0,M1=M1)
        if rank([S.a1[j]+S.a2[j] for j in (2,3)],q)<2: continue     # dim T_8(17) = 3
        j=3; ZA=[sum(S.A[j][l]*(S.a2[l][i]+(S.c[l]-S.c[j])*S.a1[l][i]) for l in range(j))%q for i in (0,1)]; step4['(ZAU)_17 != 0' if any(ZA) else '(ZAU)_17 = 0']+=1
    return dict(out),dict(step4)
print('Proposition 5, Steps 3 and 4 (z != 0):',*prop5(2*TL)); print('   control without the dimensions:',prop5(TL,dims=False)[0]); print('   z = 0, M0 nilpotent (must be empty; m_21 != 0 by (Mo)):',prop5(TL,nil=True)[0])
def step1(T):
    n=0
    for _ in timed(T):
        q=random.choice([11,13,101]); r=random.randrange(3,9); be,ga=random.randrange(q),random.randrange(q); S=Chain(1,q)
        for j in range(2):                                          # Cx + be CAx + ga A^2x + (1-r)Ax = 0
            c=random.choice([0,0,random.randrange(q)]); S.step(c,('Z',),rel=(c,(be*c+1-r)%q,ga))
        X=[[S.x[j][0],S.a1[j][0],c*S.x[j][0]%q,c*S.a1[j][0]%q,S.a2[j][0]] for j,c in enumerate(S.c)]; n+=lead(X,q)
    return n
print('   Step 1 (must be 0):',step1(TL))
# --- Lemma 10 ----------------------------------------------------------------------------------------------------------------------------
def lemma10(T,useK=True,conds=('Z','ZA','ZC')):
    good=0; other=Counter()
    for _ in timed(T):
        q=random.choice([7,11,101]); S=Chain(1,q); pool=[random.randrange(q) for _ in range(3)]; ok=True
        for j in range(4):
            S.step(random.choice(pool),conds)
            X=[[S.x[l][0],c*S.x[l][0]%q,S.a1[l][0],c*c*S.x[l][0]%q,c*S.a1[l][0]%q,S.a2[l][0]] for l,c in enumerate(S.c)]
            if rank(X,q)!=j+1 or (j<2 and rank([r[:3] for r in X],q)!=j+1): ok=False; break
            a3=[sum(S.A[l][h]*S.a2[h][0] for h in range(l))%q for l in range(j+1)]
            Y=[[S.a1[l][0],c*S.a1[l][0]%q,c*c*S.a1[l][0]%q,S.a2[l][0],c*S.a2[l][0]%q,a3[l]] for l,c in enumerate(S.c)]
            if useK and rank(Y,q)<j-1: ok=False; break              # e_29 and J Q_2 are independent in T_8, so dim <= 20-s
        if not ok: continue
        c=S.c; cp=sorted((i,j) for i in range(4) for j in range(i) if S.A[i][j]); nodes=len(set(c[:4]))==2 and sorted(c.count(x) for x in set(c))==[2,2]
        o=[x[0]!=0 for x in S.a1]; u=[x[0]!=0 for x in S.a2]
        # Lemma 10 up to a permutation of the first three stages: two pairs of equal nodes, coupled in pairs, the last stage ends one of the pairs
        struct=nodes and len(cp)==2 and {x for p in cp for x in p}=={0,1,2,3} and all(c[i]==c[j] for i,j in cp) and not any(u) and sum(o)==2 and o[3]
        if struct: good+=1
        else: other[(''.join('%d'%sorted(set(c),key=c.index).index(x) for x in c),tuple((i+12,j+12) for i,j in cp))]+=1
    return good,sum(other.values()),other.most_common(3)
print('Lemma 10: with the structure, without, examples (node pattern, couplings):',lemma10(4*TL)); print('   control without K:',lemma10(2*TL,useK=False)); print('   control without ZCv = 0:',lemma10(2*TL,conds=('Z','ZA')))
