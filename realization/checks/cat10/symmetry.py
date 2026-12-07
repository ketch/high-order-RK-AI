"""The generators of chart 00 of (II)x(I') are, up to linear combinations over Q, those of (I)x(II') under (a,c,om)<->(e,d,g).  Same for all reflected pairs."""
from cut_ideals import *
def span(L,gens):
    ms=sorted(set(m for f in L for m in Poly(f,*gens).monoms())); return ms,[Poly(f,*gens) for f in L]
def same(L1,L2):
    gens=(a,c,d,e,x0,x1,x2,y0,y1,y2); P1=[Poly(f,*gens) for f in L1]; P2=[Poly(f,*gens) for f in L2]
    ms=sorted(set(m for f in P1+P2 for m in f.monoms())); M=lambda P:Matrix([[f.coeff_monomial(m) for m in ms] for f in P])
    r=M(P1).rank(); return r==M(P2).rank()==M(P1+P2).rank()
sw={a:e,e:a,c:d,d:c,x0:y0,y0:x0,x1:y1,y1:x1,x2:y2,y2:x2}
n=0
for Gi,Xi,kG,kX in cases():
    if Gi==1:
        A=system(Gi,Xi,kG,kX); B=system(Xi,Gi,kX,kG); L=lambda S:[f for f in S[2]+S[3]+S[4] if f!=0]
        assert same([expand(f.subs(sw,simultaneous=True)) for f in L(A)],L(B)),(Gi,Xi,kG,kX); n+=1
print(n,'pairs: the reflected system is the same system')
