"""Complete tableaux of type T2 modulo a prime from the lines of match13.   t2modp.py q file [max]"""
import sys
from tab import *
def left(F,S,c2=None):
    """stages 1..12 of T2 from d,k,w0,wp,w1,w2,w3 (everything recomputed)"""
    p=F.p; iv=F.inv; d,k,w0,wp,w1,w2,w3=[S[x] for x in ('d','k','w0','wp','w1','w2','w3')]; c2=c2 or d*iv(3)%p; H=([[]],[0],[1])
    pw=lambda x,n:[pow(x,j,p) for j in range(n+1)]; ev=lambda f,x:sum(a*pow(x,j,p) for j,a in enumerate(f))%p; J=lambda f:[0]+[a*iv(j+1)%p for j,a in enumerate(f)]
    I=lambda n:[0]+[pow(d,j+1,p)*iv(j+1)%p for j in range(1,n+1)]                  # int_0^d
    I2=[0]+[pow(d,j+2,p)*iv((j+1)*(j+2))%p for j in (1,2)]
    g=(d*iv(k)-1)%p; N6=[0,(1+g)%p]+[j*pow(d,j-1,p)%p for j in (2,3,4)]; r=k*iv(d)%p; a=r**3*(6*r*r-15*r+10)%p
    de=lambda n,*L:[sum(c*pow(x,j,p) for c,x in L)%p for j in range(n+1)]
    L=[(1,c2,[0,1]),(2,d*iv(2)%p,I2),(3,d,I(3)),(4,d,de(4,(1,d))),(4,k,N6),(5,k,de(5,(1,k),(-a,d))),(5,w0,de(5,(1,w0))),(5,wp,de(5,(1,wp)))]
    for o,x,N in L:
        if add_stage(F,H,o,x,N) is None: return None,'stage %d'%(len(H[2])+1)
    U5=F.null([de(5,(1,k),(-a,d))[1:],pw(w0,5)[1:],pw(wp,5)[1:]],5); U5=[[0]+u for u in U5]
    t,_=F.solve([[ev(J(u),w0),ev(J(u),wp)] for u in U5],[ev(J(u),w1) for u in U5],2); L1=de(6,(1,w1),(-t[0],w0),(-t[1],wp))
    if add_stage(F,H,6,w1,L1) is None: return None,'stage 10'
    return H,(U5,L1)
def left2(F,H,S,U5,L1,nu):
    """stages 11, 12; nu: moments 0..7 of nu_12"""
    p=F.p; iv=F.inv; w0,wp,w1,w2,w3=[S[x] for x in ('w0','wp','w1','w2','w3')]; de=lambda n,*L:[sum(c*pow(x,j,p) for c,x in L)%p for j in range(n+1)]
    # L2 = delta_w2 - s0 delta_w0 - s1 delta_wp in <nu J, nu (t-w3)> on V_6
    q1=[nu[j+1]*iv(j+1) for j in range(1,7)]; q2=[nu[j+1]-w3*nu[j] for j in range(1,7)]; D=[[pow(x,j,p) for j in range(1,7)] for x in (w2,w0,wp)]
    s,fr=F.solve([[q1[j],q2[j],D[1][j],D[2][j]] for j in range(6)],[D[0][j] for j in range(6)],4)
    if s is None: return 'L2'
    L2=de(6,(1,w2),(-s[2],w0),(-s[3],wp))
    if add_stage(F,H,6,w2,L2) is None: return 'stage 11'
    if add_stage(F,H,7,w3,nu) is None: return 'stage 12'
def right(F,c,od,nd,fn,c2,c3,rand=True):
    """reflected half with 13 stages (dim F_4 = 3), scale c"""
    p=F.p; iv=F.inv; H=([[]],[0],[1]); sc=lambda N:[0]+[a*pow(c,j+1,p)%p for j,a in enumerate(N)]; L=[(1,c2,[1]),(2,c3,[iv(6),iv(12)]),(3,1,[iv(2),iv(3),iv(4)])]+list(zip(od,nd,fn)); nf=[]
    for o,x,N in L:
        f=add_stage(F,H,o,x*c%p,sc(N[:o]),rand)
        if f is None: return None,'right stage %d'%(len(H[2])+1)
        nf.append(f)
    return H,nf
def parse(l):
    a=l.split('|'); w=a[0].split(); S=dict(zip(w[4::2],map(int,w[5::2]))); S['c']=int(w[3]); od=[int(x.split(':')[0]) for x in a[1].split()]; nd=[int(x.split(':')[1]) for x in a[1].split()]
    return S,od,nd,[list(map(int,x.split())) for x in a[2:]]
def weight(F,HR):
    """polynomial (in s) of the one-dimensional U_6 of the right half"""
    A,C,z=square(HR); m=len(z); w=words(F,A,C,z,6)[6]; N=F.null([[v[j] for v in w] for j in range(m)],len(w)); return [[sum(a*v[m+j] for a,v in zip(n,w))%F.p for j in range(7)] for n in N]
def dimsF(F,T,Q=8):
    A,C,eta,b=T; n=len(b); lev=words(F,A,C,eta,Q); return [len(lev[k])-k-1 for k in range(2,Q+1)]
def complete(F,l,tries=40):
    S,od,nd,fn=parse(l); p=F.p; why=None
    HL0,x=left(F,S)
    if HL0 is None: return None,x
    for _ in range(tries):
        c2,c3=[F.rnd.randrange(2,p) for _ in (0,1)]
        if c2==c3: continue
        HR,y=right(F,S['c'],od,nd,fn,c2,c3)
        if HR is None: why=y; continue
        U=weight(F,HR)
        if len(U)!=1: why='dim U_6 %d'%len(U); continue
        om=refl(U[0],p); nu=[sum(a*F.inv(i+j+1) for i,a in enumerate(om))%p for j in range(8)]
        HL=tuple([list(r) for r in q] if k==0 else list(q) for k,q in enumerate(HL0)); e=left2(F,HL,S,x[0],x[1],nu)
        if e: return None,e
        T=join(F,HL,HR)
        if isinstance(T,str): why=T; continue
        if 0 in T[2]: why='eta = 0'; continue
        return T,(S,nd)
    return None,why
if __name__=='__main__':
    q=int(sys.argv[1]); F=Fp(q); mx=int(sys.argv[3]) if len(sys.argv)>3 else 99; n=0
    for l in open(sys.argv[2]):
        if not l.startswith('SOL clean'): continue
        T,i=complete(F,l); print(l.split('|')[0],l.split('|')[1])
        if T is None: print('   not built:',i); continue
        n+=1; print('   nodes',T[1]); print('   A eta = C eta:',all((sum(a*e for a,e in zip(r,T[2]))-c*e)%q==0 for r,c,e in zip(T[0],T[1],T[2])),' dim F_2..F_8',dimsF(F,T)); print('   violated words by length 0..14:',caterpillars(F,T,14),flush=True)
        Ab=ordinary(F,T); print('   b',Ab[1]); print('   trees (order, number, violated):',alltrees(q,*Ab,12),flush=True)
        if n>=mx: break
