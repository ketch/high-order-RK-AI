"""Numerical I-alpha F2 opening-coordinate check on the three known right ends."""
from pathlib import Path
import sys
import mpmath as mp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tableaux import ROOT,read,dot

def echelon(rows):
    basis={}
    for row in rows:
        v=list(row)
        for i in range(len(v)):
            if abs(v[i])<mp.mpf('1e-48'):v[i]=0
            elif i in basis:v=[x-v[i]*y for x,y in zip(v,basis[i])]
            else:
                basis[i]=[x/v[i] for x in v]
                break
    return basis

def run(file):
    import json, sympy as sp
    size=25
    mp.mp.dps=125
    A,b=read(file,size)
    x=[1-sum(row) for row in A[::-1]]
    eta=b[::-1]
    A=[list(col[::-1]) for col in list(zip(*A))[::-1]]
    F={};w=eta;levels={}
    for k in range(1,7):
        Cw=[v*y for v,y in zip(x,w)]
        Aw=[dot(row,w) for row in A]
        F=echelon(list(F.values())+
                  [[dot(row,v) for row in A] for v in F.values()]+
                  [[y*z for y,z in zip(x,v)] for v in F.values()]+
                  [[y-z/k for y,z in zip(Aw,Cw)]])
        levels[k]=F;w=Cw
    c=x[3]
    def moments(k,m,end):
        rho=[mp.mpf(0)]*m;rho[end]=1
        for j in reversed(sorted(levels[k])):
            if j<m:rho[j]=-dot(levels[k][j][j+1:m],rho[j+1:])
        return [sum(r*e*(z/c)**i for r,e,z in zip(rho,eta,x)) for i in range(1,k+1)]
    F7=moments(5,7,6)
    d=2*F7[0]/F7[1]-1
    n=moments(6,9,8);n1=n[0]*6/n[2]
    assert abs(F7[3]/F7[1]-2)<mp.mpf('1e-38')
    ann=echelon([moments(5,11,j) for j in range(1,11) if j not in levels[5]])
    assert len(ann)==4
    # Fix the true quintic to the leading coefficient of J q4.
    u,=set(range(5))-set(ann)
    f=[mp.mpf(0)]*5;f[u]=mp.mpf(1)
    for i in reversed(sorted(ann)):f[i]=-dot(ann[i][i+1:],f[i+1:])
    f=[z/(5*f[-1]) for z in f]
    aa,bb=sp.symbols('a b')
    chart=json.loads((Path(__file__).with_name('openings.json')).read_text())[0]
    def ev(expr):
        terms=sp.Poly(expr.replace('^','**'),aa,bb,domain=sp.QQ).terms()
        return sum(mp.mpf(int(v.p))/int(v.q)*d**i*n1**j for (i,j),v in terms)
    h=list(map(ev,chart['h'])); q=list(map(ev,chart['q']))
    i=max(range(5),key=lambda j:abs(q[j]))
    l=(f[i]-h[i])/q[i]
    assert max(abs(z-(y+l*v)) for z,y,v in zip(f,h,q))<mp.mpf('1e-32')
    # Independently recover the two parameters used by the reduced F2 curve.
    G=x[9]/c
    assert abs(G-x[10]/c)<mp.mpf('1e-40')
    fn=[z/f[0] for z in f];ext=h+[mp.mpf(0)]
    B=fn[-1]*4/(6*h[-1])
    model=[mp.mpf(1)]+[B*(j+1)/(j-1)*(ext[j-1]-G*ext[j]) for j in range(2,6)]
    assert max(abs(z-w) for z,w in zip(model,fn))<mp.mpf('1e-30')
    residual=(12*G**4-25*G**3+11*G**2)*B-36*G**3+54*G**2+6*G-12
    assert abs(residual)<mp.mpf('1e-30')
    print('[N]',file.name,'reduced I-alpha F2 curve at the actual repeated node, residual',mp.nstr(residual,4))
    T=lambda v:[0]+v
    J=lambda v:[0]+[mp.mpf(z)/(i+2) for i,z in enumerate(v)]
    pad=lambda v,n:v+[0]*(n-len(v))
    assert len(echelon([pad(v,6) for v in (h,q,T(h),T(q),J(f))]))<=4
    Q=[pad(v,7) for v in (f,T(f),T(T(f)),J(f),T(J(f)),J(J(f)))]
    assert len(echelon(Q))==6
    assert len(echelon(Q+[pad(J(J(q)),7)]))==6
    K=[1,-27,225,-825,1485,-1287,429]
    normal=[(-1)**j*mp.det(mp.matrix([v[:j]+v[j+1:] for v in Q])) for j in range(7)]
    shifted=[normal[j+1]-G*normal[j] for j in range(6)]
    pivot=max(range(6),key=lambda j:abs(n[j]))
    residual=max(abs(s0*n[pivot]-shifted[pivot]*n[j]) for j,s0 in enumerate(shifted))
    assert residual<mp.mpf('1e-65')*max(1,max(map(abs,normal))*max(map(abs,n)))
    print('[N]',file.name,'stage-eleven shifted moments proportional to the stage-nine row, residual',mp.nstr(residual,4))
    scale=sum(k*m*c**j for j,(k,m) in enumerate(zip(K,normal)))
    derivative=sum(j*k*m*c**(j-1) for j,(k,m) in enumerate(zip(K,normal)) if j)
    assert abs(scale)<mp.mpf('1e-75') and abs(derivative)>mp.mpf('1e-12')
    print('[N]',file.name,'right I-alpha coordinates recover the actual quintic;',
          'F2 minors, second-integral determinant and rank six verified;',
          'scale residual',mp.nstr(abs(scale),4),'derivative',mp.nstr(derivative,8))

    return f, normal, G

if __name__=='__main__':
    files=[ROOT/'search/solutions'/('s25_p14_realization_%s.txt'%n) for n in ('medium','minerr','smallcoef')]
    assert len(files)==3
    for file in files:run(file)
