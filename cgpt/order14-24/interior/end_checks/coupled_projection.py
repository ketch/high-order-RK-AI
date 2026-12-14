"""Cramer coefficients for the coupled-node scale resultant on a plane curve."""
from compact_open import *
from algebra import scale_resultant,det,qcols
def conv(v,w):
    return [sum((v[j]*w[i-j] for j in range(len(v)) if 0<=i-j<len(w)),pol(0)) for i in range(len(v)+len(w)-1)]
def coupled(f):
    rows=qcols(f)
    M,content=prim(cof(rows))
    assert M[-1]
    E=[]
    for i in range(5):
        reduced=rows[:i]+rows[i+1:]
        E.append([(-1)**(i+j)*K[j]*det([r[:j]+r[j+1:6] for r in reduced]) for j in range(6)])
    flat,econtent=prim([v for row in E for v in row]);E=[flat[i*6:(i+1)*6] for i in range(5)]
    U,V,X,Y,Z=E
    H=[u-v+x for u,v,x in zip(conv(U,conv(Z,Z)),conv(V,conv(Y,Z)),conv(X,conv(Y,Y)))]
    H,contentH=prim(H)
    # The polynomial common content of H also gives possible nodes.
    return [k*v for k,v in zip(K,M)],H,contentH
