"""Rank-drop directions above a simultaneous zero of the five shape coordinates."""
from algebraic_jets import *
from algebra import cof,qcols
from fractions import Fraction
from math import factorial

def initial_form(v,L,origin):
    # Lowest degree in the local parameters L, b-origin. Derivative evaluations
    # in k are taken modulo L^n; reaching precision never certifies a leading term.
    for cap in (6,12,20,35):
        low=cap;coeff={};der=v
        for j in range(min(v.deg()[1],cap-1)+1):
            if j>low:break
            u=ev(der,origin,L**(cap-j))
            if u:
                val,h=valuation(u,L);d=val+j
                if d<=low:
                    coeff[j]=(d,h.rem(L)*Fraction(1,factorial(j)))
                    low=d
            der=Poly(partial(der.p,1))
        if low<cap:
            return low,sum((c*b**j for j,(d,c) in coeff.items() if d==low),pol(0))
    raise ArithmeticError('insufficient initial precision')

def ranks(C,fs,L,F,r):
    nu,cone=initial_form(C,L,r)
    if not nu:return 0
    pieces=[initial_form(z,L,r) for z in fs]
    s=min(v for v,h in pieces)
    sh=[v if d==s else pol(0) for d,v in pieces]
    if not sh[0] or not sh[-1]:return 0
    minors=[v.rem(L) for v in cof(qcols(sh))]
    H=F.get(cone)
    for v in minors:
        if v:H=H.gcd(F.get(v))
    H=F.strip(H,[sh[0],sh[-1]])
    if H.degree()<=0:return 0
    contribution=0
    for Q,e in H.factor_list()[1]:
        mult=e
        if Q.degree()==1:
            centre=b-F.unpack(Q.monic())
            tangent=F.get(cone)
            if not tangent.diff(F.b).evaluate(F.b,F.get(centre).LC):
                if not ev(C,r+L*centre,L**(nu+2)):mult=max(2,mult)
        contribution+=10*mult*Q.degree()*L.deg()[0]
        print('[X] tangent with unit outer coordinates and rank loss; degree over opening',Q.degree(),
              'opening degree',L.deg()[0],'effective local rank-drop multiplicity at least',mult,flush=True)
    return contribution

def run(index):
    C,fs=initial()
    from fixed_bases import bases
    L=bases(C,fs)[index];F=Fibre(L)
    common=fs[0]
    for v in fs[1:]+[C]:
        common=fibre_gcd(L,common,v)
        if common.deg()[1]<=0:break
    extra=0
    for q,m in F.get(common).factor_list()[1]:
        if q.degree()==1:extra+=ranks(C,fs,L,F,b-F.unpack(q.monic()))
    de=max(f.deg()[1] for f in fs)
    C=rev(C,1,C.deg()[1]);fs=[rev(f,1,de) for f in fs]
    if not any(ev(v,pol(0),L) for v in [C,*fs]):extra+=ranks(C,fs,L,F,pol(0))
    print('[X] rank-drop tangent charge on fixed factor',index,extra,flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
