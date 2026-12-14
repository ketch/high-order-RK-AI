"""Necessary opposite-plane scalar identity in an arbitrary characteristic-zero or residual field."""
from fractions import Fraction
from itertools import combinations
from math import factorial
K=[0,1,-27,225,-825,1485,-1287,429]
def plus(x,y):
    return [(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0) for i in range(max(len(x),len(y)))]
def scale(a,s):return [s*q for q in a]
def der(a):return [i*x for i,x in enumerate(a) if i]
def J(a):return [0]+[x*Fraction(1,i+1) for i,x in enumerate(a)]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def pair(f,g):
    return sum(v*z*Fraction(factorial(i)*factorial(j),factorial(i+j+1))
               for i,v in enumerate(f) for j,z in enumerate(g))
def dop(f,z):return plus(plus([0]+der(f),scale(der(f),-z)),scale(der(K),z*f[1]))
def matrix_inverse2(M):
    (a,b),(c,d)=M
    v=(a*d-b*c).inv()
    return [[d*v,-b*v],[-c*v,a*v]]
def matmul(A,B):return [[dot(r,c) for c in zip(*B)] for r in A]
def rref(A):
    A=[list(r) for r in A];i=0;piv=[]
    for j in range(len(A[0])):
        pos=next((l for l in range(i,len(A)) if A[l][j]),None)
        if pos is None:continue
        A[i],A[pos]=A[pos],A[i]; A[i]=scale(A[i],A[i][j].inv())
        for l in range(len(A)):
            if l!=i:A[l]=plus(A[l],scale(A[i],-A[l][j]))
        piv.append(j);i+=1
        if i==len(A):break
    return A,piv
def quantities(f,z,s):
    from algebra_mod import elt
    u=plus(dop(f,z),scale(f,s));left=[f,u]
    monos=[[0]*j+[1] for j in range(1,7)]
    mat=[[pair(v,t) for t in monos] for v in [f,u,J(f),J(u)]]
    R,piv=rref(mat)
    if len(piv)!=4:raise ZeroDivisionError
    right=[]
    for i in sorted(set(range(6))-set(piv)):
        vec=[elt(0) for _ in range(7)];vec[i+1]=elt(1)
        for j,ix in enumerate(piv):vec[ix+1]=-R[j][i]
        right.append(vec)
    H=[[pair(der(v),g)-v[1]*g[1]*Fraction(1,56) for g in left] for v in right]
    T=[[pair([0]+der(v),g) for g in left] for v in right]
    L=matmul(T,matrix_inverse2(H))
    # The free columns of the rref give identity coordinates on this kernel.
    free=[i+1 for i in sorted(set(range(6))-set(piv))]
    S=[];membership=[]
    for r,v in zip(L,right):
        Lv=plus(scale(right[0],r[0]),scale(right[1],r[1]))
        Sv=plus(plus([0]+der(v),scale(der(Lv),-1)),scale(der(K),Lv[1]))
        row=[Sv[i] for i in free]
        residual=plus(Sv,plus(scale(right[0],-row[0]),scale(right[1],-row[1])))
        S.append(row);membership+=residual
    for i in range(2):S[i][i]+=1
    LS=matmul(L,S)
    tr=S[0][0]+S[1][1];b=LS[0][0]+LS[1][1]
    trace=(b-tr*L[0][0])*(b-tr*L[1][1])-tr*tr*L[0][1]*L[1][0]
    return membership,trace
