"""Test of the claim behind NOTES.md: for e<=K-1 evaluations of order K (instead of K+1) suffice for the scaling z; only (O) uses the order K+1.
First part: dense order K, K evaluations of order K, then g-1 evaluations of order K+1. Second part: front e, then one stage of order e+1 with the functional psi=pi (or a random one, control).
python3 t_join2.py K e"""
import sys,os; K,e=int(sys.argv[1]),int(sys.argv[2]); from modp import *
from joinnl import *
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../nonlinear/build'))
import plans,nl,json
T=plans.load(); Dn=json.load(open(os.path.join(plans.HERE,'dense_plans.json')))
plan=plans.dense_plan(K,T,Dn); (s,good),sd=plans.attempt(lambda x:plans.first_part(plan,x),range(60)); A0=s.matrix()
def dense_rows(A,j):
    n=len(A); F,_=forest_spans(A,j); G=functionals(F,j,n); R,pv=rref(G[:,::-1]); R=R[:,::-1]; D=np.zeros((j+1,n),np.int64)
    for i in range(j+1): d=j-int(pv[i]); assert R[i,n+d]==1 and np.count_nonzero(R[i,n:])==1; D[d]=R[i,:n]
    return D
def add_evals(A,j,xs):
    """stages with value y(x)+O(h^{j+1}): rows of order j-1 for the integral"""
    D=dense_rows(A,j-1); m=len(A); B=np.zeros((m+len(xs),)*2,np.int64); B[:m,:m]=A
    for i,x in enumerate(xs):
        for d in range(j): B[m+i,:m]=(B[m+i,:m]+pow(x,d+1,P)*int(IV[d+1])%P*D[d])%P
    return B
R=lambda: random.randrange(2,P)
A1=add_evals(A0,K,[R() for _ in range(K)]); marks=[R() for _ in range(K)]; A1=add_evals(A1,K+1,marks); n1=len(A1)
pi=nl.polyfrom([0]+marks); rp=nl.reflect(pi); seq=__import__('plans').load()[0,0,e]['seq']
for name in ('psi','random'):
    for ex in (K,K+1):
        L=nl.NL(400,5); L.linear=True; L.q=-1; L.UR={j:nl.null(L.table(j)[0]) for j in range(e+2)}; L.UG=dict(L.UR)
        L.run(seq[:-1]); nl.finish_second(L,e,np.array([R() for _ in range(2*e+3)]),0)
        f=np.array([nl.polyint01(rp,[0]*d+[1]) for d in range(e+2)],np.int64) if name=='psi' else np.array([R() for _ in range(e+2)]); L.stage(R(),e+1,f)
        A2,X2,b2=reverse(L.matrix(),L.c,L.z)
        for p in (K+e+3,):
            if 2*(ex+1)<=p-1: print("ex",ex,"not possible"); continue
            r=join(A1,K,A2,X2,b2,p,ex)
            print(name,"ex",ex,"p",p,"->",None if r is None else r if isinstance(r,str) else ("stages",len(r[0]),"order",classical_order(*r,p+1)))
F,_=forest_spans(A1,K+2)
for j in range(K+3): G=functionals(F,j,n1); r=len(rref(G[:,n1:])[1]); print("first part: order",j,"functionals",r,"of",j+1,"null rows",len(G)-r)
