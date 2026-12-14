"""Intersection orders of the reduced determinant on smooth boundary branches."""
from itertools import permutations
from fractions import Fraction
from a2_quartic_sections import gram
from central_matrix import global_forms


def contact(f,g,w,K,corank,limit=18):
    zero,one=K.zero,K.one
    base=global_forms(0);end=global_forms(1)
    B=[[[K.convert(x) for x in r] for r in form] for form in base]
    M=[[[K.convert(y-x) for x,y in zip(r,s)] for r,s in zip(F,G)] for F,G in zip(base,end)]
    A=[[[x+w*y for x,y in zip(r,s)] for r,s in zip(F,G)] for F,G in zip(B,M)]
    fix=lambda z:next(i for i,v in enumerate(z) if v)
    fi=[i for i in range(5) if i!=fix(f)]
    gi=[j for j in range(5) if j!=fix(g)]
    def val(m,x,y):
        return sum((y[j]*sum((a*b for a,b in zip(r,x) if a and b),zero)
                    for j,r in enumerate(m) if y[j]),zero)
    jac=[[sum(g[j]*F[j][i] for j in range(5)) for i in fi]+
         [sum(x*y for x,y in zip(F[j],f)) for j in gi]+[val(G,f,g)] for F,G in zip(A,M)]
    # Augment by I to retain the exact solve for every new jet order.
    J=[r+[K.convert(int(i==j)) for j in range(8)] for i,r in enumerate(jac)]
    piv=[]
    for col in range(9):
        i=len(piv)
        hit=next((r for r in range(i,8) if J[r][col]),None)
        if hit is None:continue
        J[i],J[hit]=J[hit],J[i]
        inv=one/J[i][col];J[i]=[x*inv for x in J[i]]
        for j in range(8):
            if j==i:continue
            z=J[j][col]
            if z:J[j]=[x-z*y for x,y in zip(J[j],J[i])]
        piv.append(col)
    if len(piv)!=8:return corank,'singular: corank bound'
    fre,=set(range(9))-set(piv)
    fs,gs,ws=[f],[g],[w]
    # Convolutions are truncated at the current order only.
    def mul(x,y,k):
        return [sum((a*y[d-i] for i,a in enumerate(x[:d+1]) if d-i<len(y) and a and y[d-i]),zero)
                for d in range(k+1)]
    def add(x,y):return [i+j for i,j in zip(x,y)]
    def neg(x):return [-v for v in x]
    ell=[]
    for k in range(limit+1):
        if k:
            rhs=[-sum((val(F,fs[i],gs[k-i]) for i in range(1,k)),zero)
                 -sum((ws[h]*val(G,fs[i],gs[k-h-i]) for h in range(1,k)
                       for i in range(k-h+1) if ws[h]),zero) for F,G in zip(A,M)]
            v=[zero]*9;v[fre]=one if k==1 else zero
            for i,j in enumerate(piv):
                v[j]=sum(x*y for x,y in zip(J[i][9:],rhs))-J[i][fre]*v[fre]
            assert all(sum(x*y for x,y in zip(row,v))==z for row,z in zip(jac,rhs))
            ff=[zero]*5;gg=ff.copy()
            for i,z in zip(fi,v[:4]):ff[i]=z
            for j,z in zip(gi,v[4:8]):gg[j]=z
            fs.append(ff);gs.append(gg);ws.append(v[-1])
        gg=gs[k]
        zz=[sum(ws[h]*gs[k-h][j] for h in range(k+1)) for j in range(5)]
        e=[sum((K.convert(gram(i,j+1)-gram(i,j))*gg[j-1]+K.convert(gram(i,j))*zz[j-1])
               for j in range(1,6))*Fraction(1,(i-1)*i) for i in range(3,8)]
        ell.append(e)
        if k<corank:continue
        es=list(map(list,zip(*ell))); ff=list(map(list,zip(*fs)))
        lead=ff[4]
        def inner(a,b):
            v=[zero]*(k+1)
            for r,s in zip(a,b):v=add(v,mul(r,s,k))
            return v
        nxt=neg(inner(ff[:4],es[1:]))
        last=neg(add(mul(lead,inner(ff[:3],es[2:]),k),mul(ff[3],nxt,k)))
        edge=[mul(lead,es[j],k) for j in [3,4]]+[nxt]
        Q=[es[i:i+3]+[edge[i]] for i in range(3)]+[edge+[last]]
        z=zero
        for p in permutations(range(4)):
            u=[one]
            for i,j in enumerate(p):u=mul(u,Q[i][j],k)
            z+=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])*u[k]
        if z:return k,'smooth exact contact'
    return limit+1,'smooth exact lower bound'
