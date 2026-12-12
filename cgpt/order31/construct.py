"""Numerical order-31 construction using a rank-one quadratic cancellation."""
from pathlib import Path
from types import SimpleNamespace
import sys

here = Path(__file__).resolve().parent
src = here.parents[1] / 'realization/moderate/explicit4'
sys.path.insert(0, str(src))
from build4 import (mp, mpf, load, reflected, Sys, E_, I_, J, tx, ft,
                    null, app, fJ, coefrows, join, write, pmul)

def mix(fs, w):
    return [mp.fdot(w, col) for col in zip(*fs)]

def choice(M, n):
    basis = null(M, n)
    assert basis
    return mix(basis, [mpf(11)**i for i in range(len(basis))])

def restrictions(U, x):
    return [v for u in U for v in (J(u), tx(u, x))]

def predictor(I):
    A,b = load(src/'data/s32_p16_first.txt',32)  # data/s32_p16_first.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    S = Sys(A,b,16,True)
    lo,hi=27,28
    assert abs(S.c[lo]-S.c[hi])<mpf('1e-90')
    mid=S.n
    row=[(u+v)/2 for u,v in zip(S.A[lo],S.A[hi])]
    for r in S.A: r.append(mpf(0))
    S.A.append(row+[mpf(0)])
    S.z.append(mpf(1)); S.c.append(S.c[lo]); S.n+=1
    def profile():
        tree=list(S.z)
        for _ in range(7):
            tree=[mp.fdot(r,tree) for r in S.A]
        return [v-c**7/mp.factorial(7) for v,c in zip(tree,S.c)]
    def stage(x,j,f):
        r=S.stage(x,j,f)
        if j==14:
            t=profile()
            a=(t[lo]-t[hi])**2/2
            defect=mp.fdot(r,[v*v for v in t])
            for k,w in ((lo,1),(hi,1),(mid,-2)):
                r[k]-=defect*w/a
        return r
    # Before the final preparations there are five degree-13 directions missing.
    for i,j in enumerate([10]+[11]*2+[12]*3+[13]*4):
        x=mpf(3+(37*i)%89)/97
        stage(x,j,choice(restrictions(S.U(j-1),x),j+1))
    nodes=[mpf(j)/17 for j in (2,5,9,13,3,7,11,15,1,4,8,12)]
    h=6
    Es=[E_(y,16) for y in nodes[:h]]
    Hs=[I_(y,15) for y in nodes[:h]]
    for k in range(h,0,-1):
        x=mpf(5+(29*k)%83)/97
        fs=Hs[:k]+[v[:15] for v in Es[:k-1]]
        w=choice([[app(f,u) for f in fs] for u in restrictions(S.U(13),x)],len(fs))
        assert abs(w[k-1])>mpf('1e-50')
        stage(x,14,mix(fs,w))
    marked=[(mpf(1),32)]
    for y in nodes[:14-I]:
        S.stage(y,15,E_(y,16))
        marked.append((y,S.n-1))
    assert not S.U(14) and len(marked)+1==16-I
    return S,marked,coefrows(S,14)

def adjoint(marks,I,d):
    A,b = load(src/'../../../search/solutions/s25_p14_realization_smallcoef.txt',25)
    S = reflected(A,b,14,44)
    e = 14
    orders = [9]+[10]*2+[11]*3+[12]*4+[13]*5+({5:[14]*2,6:[13],7:[]}[I])
    for i,j in enumerate(orders):
        x = mpf(3+(37*i)%89)/97
        f = choice(restrictions(S.U(j-1),x),j+1)
        S.stage(x,j,f)
    w = [mpf(1)]
    for m in marks: w=pmul(w,[1-m,-d])
    nodes=[mpf(j)/23 for j in (3,5,8,12,15,18,21)[:I]]
    psi=[None]*(I+1)
    for i in range(I,-1,-1):
        psi[i]=[mp.fsum(v/(k+j+1)/d**(k+j+1) for j,v in enumerate(w)) for k in range(32)]
        if i: w=pmul(w,[-nodes[i-1],1])
    F=[psi[0]]+[fJ(v) for v in psi[1:]]
    prepared=[]
    for k in range(I,0,-1):
        x=mpf(7+(31*k)%83)/101
        fs=[u[:e+1] for u in F[:k+1]+psi[1:k]]
        M=[[app(f,v) for f in fs] for v in restrictions(S.U(e-1),x)]
        a=choice(M,len(fs)); assert abs(a[k])>mpf('1e-40')
        f=mix(fs,a); S.stage(x,e,f); prepared.append(f)
    fs=[F[0][:e+1]]+prepared
    S.stage(mpf(61)/103,e,mix(fs,[1]*len(fs)))
    rho=S.row(e,F[0])
    for i,x in enumerate(nodes,1):
        rho=S.stage(x,e+1,psi[i],mp_row=[-r for r in rho])
    assert not S.U(e)
    return S,rho,coefrows(S,e),SimpleNamespace(marks=marks,d=d)

def main():
    mp.mp.dps=124
    a,d=mpf(17)/19,mpf(23)/25
    I=7
    L,st,B=predictor(I)
    R,r,H,P=adjoint([mpf(0)]+[a*y for y,_ in st],I,d)
    print('Predictor and adjoint sizes',L.n,R.n,flush=True)
    A,b=join(L,a,st,B,14,R,r,H,P,14)
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else here
    outfile=folder/f's{len(b)}-p31.txt'
    write(outfile,A,b,['Numerical explicit Runge-Kutta method of classical order 31.',
                       'One-based stage indices.'],digits=110)

if __name__=='__main__':main()
