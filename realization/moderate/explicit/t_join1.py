"""Test of joinnl.join on the situation of Theorem E (dense order n, n new evaluations, I=0). python3 t_join1.py n e"""
import sys,os; n,e=int(sys.argv[1]),int(sys.argv[2]); from modp import *
from joinnl import *
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../nonlinear/build'))
import plans,nl,json
T=plans.load(); Dn=json.load(open(os.path.join(plans.HERE,'dense_plans.json')))
plan=plans.dense_plan(n,T,Dn); (s,good),sd=plans.attempt(lambda x:plans.first_part(plan,x),range(60)); A0=s.matrix(); D=s.dense(n-1); m=len(A0)
A1=np.zeros((m+n,m+n),np.int64); A1[:m,:m]=A0
for i in range(n):
    x=random.randrange(2,P)
    for d in range(n): A1[m+i,:m]=(A1[m+i,:m]+pow(x,d+1,P)*int(IV[d+1])%P*D[d])%P
F,_=forest_spans(A1,n+1); n1=len(A1)
for j in range(n+2): G=functionals(F,j,n1); r=len(rref(G[:,n1:])[1]); print("order",j,"functionals",r,"of",j+1,"null rows",len(G)-r)
seq=T[0,0,e]['seq']; L=nl.NL(400,5); L.linear=True; L.q=-1; L.UR={j:nl.null(L.table(j)[0]) for j in range(e+2)}; L.UG=dict(L.UR)
L.run(seq[:-1]); nl.finish_second(L,e,np.array([random.randrange(P) for _ in range(2*e+3)]),0); At=L.matrix()
A2,X2,b2=reverse(At,L.c,L.z); K=n
for p in (K+e+2,K+e+3):
    for ex in (K,K+1):
        if 2*(ex+1)<=p-1: continue
        try: r=join(A1,K,A2,X2,b2,p,ex)
        except AssertionError as x: print(x); continue
        if r is not None and not isinstance(r,str): print("p",p,"ex",ex,"stages",len(r[0]),"order",classical_order(*r,p+1))
