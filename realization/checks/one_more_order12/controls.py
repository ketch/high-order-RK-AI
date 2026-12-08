"""Negative controls for certify_own.py.  Every control must be rejected, at the place stated.   Run: python3 controls.py"""
import certify_own as O
from certify_own import Q,I
def expect(name,f,*words):
    try: f()
    except (AssertionError,ZeroDivisionError) as ex:
        assert all(w in str(ex) for w in words),(name,ex); print("rejected, as it must be:",name,"->",str(ex)[:90]); return
    raise SystemExit("NOT REJECTED: "+name)
z=O.newton(O.START[0]); ok,K=O.krawczyk(z,Q(1,10**60),False); assert ok
# 1. centre shifted by 1e-58, radius 1e-60
ok,_=O.krawczyk([z[0],z[1],z[2]+Q(1,10**58)],Q(1,10**60),False); assert not ok; print("rejected: Krawczyk test around a shifted centre")
# 2. a point that satisfies (e1),(e2) but not (e3), or is simply off the zero: no triangular form, conditions violated
def off(dz,msg):
    Kp=[I.of(q+d) for q,d in zip(z,dz)]; f=O.reduced; 
    def g(*a,**k):
        r,D=f(*a,**k); return [I.of(0)]*3,D            # switch off the test of the equations
    O.reduced=g
    try: expect(msg,lambda:O.build(Kp,*O.PAR[0],False),"not triangular")
    finally: O.reduced=f
off([Q(1,10**30),0,0],"c off by 1e-30"); off([0,0,Q(1,10**30)],"x off by 1e-30")
# 2b. on the curve e1=e2=0, e3 != 0
def newton2(z,h):
    z=list(z); z[2]+=h
    for _ in range(9):
        f,_=O.reduced(*[O.Dual(I.of(z[i]),[I.of(int(i==j)) for j in range(3)]) for i in range(3)])
        d=O.solve([q.d[:2] for q in f[:2]],[[q.v] for q in f[:2]]); z=[Q(round((z[i]-d[i][0].mid())*O.ONE),O.ONE) for i in(0,1)]+[z[2]]
    return z
z2=newton2(z,Q(1,1000)); f,_=O.reduced(*[I.of(q) for q in z2]); print("   on e1=e2=0: residuals",["%.1e"%float(q) for q in f])
off([p-q for p,q in zip(z2,z)],"e1=e2=0 but e3 != 0")
# 3. wrong polynomial: tL replaced by another polynomial of degree 6; own zero of the changed reduced system, then the conditions must fail
E=list(O.E); O.E[2]+=1
expect("old zero with a changed tL",lambda:O.build(K,*O.PAR[0],False))
zw=O.newton(O.START[0],12); ok,Kw=O.krawczyk(zw,Q(1,10**60),False); assert ok          # zero of the changed system: <om tL> = om(1) is now false
expect("zero of the system with a changed tL",lambda:O.build(Kw,*O.PAR[0],False),"not triangular"); O.E[:]=E
# 4. Jordan block: T != 0 gives another zero of the reduced system, for which all conditions hold but C is not diagonalizable
def words(A,C,eta,b,L):
    n=19; bad=cnt=0; st=[(eta,{0:Q(1)},0)]; mv=lambda M,y:[sum((M[i][j]*y[j] for j in range(i+1)),I.of(0)) for i in range(n)]
    while st:
        y,P,l=st.pop(); q=O.dot(b,y)-sum(v/(k+1) for k,v in P.items()); cnt+=1; bad+=not q.has0()
        if l<L: st+=[(mv(A,y),{k+1:v/(k+1) for k,v in P.items()},l+1),(mv(C,y),{k+1:v for k,v in P.items()},l+1)]
    return cnt,bad
O.TAUJ=Q(1,50); zj=O.newton(O.START[0],12); ok,Kj=O.krawczyk(zj,Q(1,10**60),False); assert ok
print("   T = 1/50: certified zero (c,g,x) =",["%.10f"%float(q) for q in Kj])
A,C,eta,b,nod=O.build(Kj,*O.PAR[0],False,True); print("   conditions with the triangular, not diagonalizable C: words %d, violated %d; entry C(12,11) = %.4f"%(*words(A,C,eta,b,11),float(C[11][10])))
expect("Jordan block (T = 1/50)",lambda:O.build(Kj,*O.PAR[0],False),"Jordan")
O.TAUJ=Q(0)
# 5. the test of the conditions: one entry of A changed by 1e-45 (row sum kept)
A,b,nod=O.build(K,*O.PAR[0],False); A[13][8]=A[13][8]+Q(1,10**45); A[13][3]=A[13][3]-Q(1,10**45)
r=O.conditions(A,b,nod,11); n=sum(o[1] for o in r); assert n>0; print("rejected: A changed by 1e-45, violated conditions:",n)
# 6. bad free parameters: two nodes that coincide
expect("c9 = c (division by 0)",lambda:O.build(K,K[0],*O.PAR[0][1:],False)); expect("c2 = c6",lambda:O.build(K,Q(4,5),(Q(2,5),None,Q(1,3),Q(2,5)),O.PAR[0][2],False))
print("ALL CONTROLS BEHAVE AS EXPECTED")
