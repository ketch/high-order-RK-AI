"""Test: joining with p=K+e+2 and the first and second parts of realization/nonlinear/build. python3 t_join0.py K e"""
import sys,os; K,e=int(sys.argv[1]),int(sys.argv[2]); from modp import *
from joinnl import *
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../nonlinear/build'))
import plans,nl,json
T=plans.load(); Dn=json.load(open(os.path.join(plans.HERE,'dense_plans.json')))
plan=plans.dense_plan(K+1,T,Dn); (s,good),sd=plans.attempt(lambda x:plans.first_part(plan,x),range(60)); A1=s.matrix()
F,_=forest_spans(A1,K+2); n1=len(A1)
for j in range(K+3): G=functionals(F,j,n1); r=len(rref(G[:,n1:])[1]); print("order",j,"functionals",r,"of",j+1,"null rows",len(G)-r)
seq=T[0,0,e]['seq']; L=nl.NL(400,5); L.linear=True; L.q=-1; L.UR={j:nl.null(L.table(j)[0]) for j in range(e+2)}; L.UG=dict(L.UR)
L.run(seq[:-1]); nl.finish_second(L,e,np.array([random.randrange(P) for _ in range(2*e+3)]),0); At=L.matrix()
A2,X2,b2=reverse(At,L.c,L.z)
for p in (K+e+2,K+e+3):
    for ex in (K,K+1):
        if 2*(ex+1)<=p-1: continue
        r=join(A1,K,A2,X2,b2,p,ex); 
        if r is not None and not isinstance(r,str): print("p",p,"ex",ex,"stages",len(r[0]),"order",classical_order(*r,p+1))
