"""Openings of type A for given data (opening I or II, V = <v0, h>), stages 1..11, then 12'..15' of orders 7, 8, 8, 8.   NOTES.md, Section 3.
Functionals are lists of values on 1, s, s^2, ... (value on 1 is 0). Unit: c_4 = c_5 = 1."""
import sys; sys.dont_write_bytecode=True
from real import *
import copy
def dims(S,js): return {j:len(S.U(j)) for j in js}
def pad(f,m): assert all(abs(c)<mpf(10)**-30 for c in f[m+1:]); return list(f[:m+1])+[mpf(0)]*(m+1-len(f))
def add(*cs): m=max(len(f) for _,f in cs); return [mp.fsum(c*(f[i] if i<len(f) else 0) for c,f in cs) for i in range(m)]
def s_(f): return tx(f,mpf(0))
def func(fs,vals,j):
    """functional on sP_(j-1) with given values (free components 0); raises ValueError if inconsistent"""
    f,fr=solve([pad(f,j)[1:] for f in fs],[mpf(v) for v in vals]); return [mpf(0)]+f,len(fr)
def ann(fs,j): return [[mpf(0)]+f for f in null([pad(f,j)[1:] for f in fs],j)]
def ap(nu,f): return app(nu,pad(f,len(nu)-1))
def chk(S,H,x,nu):
    sc=max(map(abs,nu)); return max([abs(ap(nu,g))/sc for f in S.U(H-1) for g in (J(f),tx(f,x))]+[mpf(0)])
def st(S,x,H,nu,name,verbose=True):
    sc=max(map(abs,nu)); nu=[c/sc for c in nu]; c=chk(S,H,x,nu); S.stage(x,H,nu)
    if verbose: print("  %-4s order %d node %s conditions %s max|row| %s"%(name,H,mp.nstr(S.c[-1],10),mp.nstr(c,2),mp.nstr(max(map(abs,S.A[-1])),4)),dims(S,range(3,10)))
    assert c<mpf(10)**-30,(name,c)
def classical(a,b):
    """general classical method of order 4 with nodes 0, a, b, 1"""
    g=6*a*b-4*(a+b)+3; b2=(2*b-1)/(12*a*(b-a)*(1-a)); b3=(1-2*a)/(12*b*(b-a)*(1-b)); b4=g/(12*(1-a)*(1-b)); r5=[1-b2-b3-b4,b2,b3,b4]
    a32=b*(b-a)/(2*a*(1-2*a)); a42=(1-a)*(a+b-1-(2*b-1)**2)/(2*a*(b-a)*g); a43=(1-2*a)*(1-a)*(1-b)/(b*(b-a)*g); return Sys([[],[a],[b-a32,a32],[1-a42-a43,a42,a43]],r5,4,False)
p3=[mpf(0),mpf(1)/2,-mpf(3)/2,mpf(1)]
def polymul(a,b):
    r=[mpf(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def build11(fam,par,hid,verbose=True):
    """fam: 'Ib' (par = x) or 'IIa' (par = k), F4; hid = (r2, r3, x6, x8, x10); x6 is not used for II, x8 not for Ib. Returns the system and v0"""
    r2,r3,x6,x8,x10=hid; S=classical(r2,r3); n=20; ff=lambda i:[mpf(mp.ff(d,i)) for d in range(n)]; o1=[mpf(1) if d==1 else mpf(0) for d in range(n)]
    if fam=='Ib': x=par; q=[mpf(0),mpf(0),mpf(1),mpf(-2),mpf(1)]; h=tx(q,x); e=(24*x**2-24*x-12)/(8*x**3-11*x**2)
    else: k=par; q=tx(p3,k); h=J(q); e=(72*k**3-108*k**2+12*k+12)/(6*k**4-10*k**3+3*k**2)
    v0=[mpf(0),mpf(1)]+[e*h[j]/(j-1) for j in range(2,6)]; V=[v0,h]
    if fam=='Ib':
        d=-mp.fsum(j*c for j,c in enumerate(v0)); x7=(1-x6)/(1-(1+d)*x6); st(S,x6,4,lin((1,ff(1)),((1-x6)/x6,o1))[:5],"6'",verbose); n7=lin((1,ff(1)),(d,o1)); st(S,x7,5,n7[:6],"7'",verbose); x8=x
    else:
        st(S,k,4,lin((1,ff(1)),((1-k)/k,o1))[:5],"6'",verbose); a=k**3*(6*k*k-15*k+10); n7=lin((1,E_(k,n)),(-a,E_(1,n))); st(S,k,5,n7[:6],"7'",verbose)
    n7=[mpf(0)]+n7[1:6]; assert max(abs(ap(n7,f)) for f in V)<mpf(10)**-40
    # 8': in the annihilator of V, kills Jq and (s-x8)q
    A=ann(V,5); M=[[ap(a,J(q)) for a in A],[ap(a,tx(q,x8)) for a in A]]; Z=null(M,3)
    Z=[[mp.fsum(c*a[i] for c,a in zip(z,A)) for i in range(6)] for z in Z]; n8=next(z for z in Z if len(rref([z[1:],n7[1:]],None,mpf(10)**-25)[1])==2); st(S,x8,5,n8,"8'",verbose)
    def pos(S,nu,H):     # node from nu((s-x) f) = 0 on U(H-1)
        F=S.U(H-1); f=max(F,key=lambda f:abs(ap(nu,f))); x=ap(nu,s_(f))/ap(nu,f)
        for c in S.c:
            if abs(x-c)<mpf(10)**-30: x=c
        return x
    n9=ann([g for v in V for g in (v,J(v),s_(v))],6); assert len(n9)==1; n9=n9[0]; st(S,pos(S,n9,6),6,n9,"9'",verbose)
    A=ann([v0,J(v0),s_(v0)],6); Z=null([[ap(a,J(h)) for a in A],[ap(a,tx(h,x10)) for a in A]],3); Z=[[mp.fsum(c*a[i] for c,a in zip(z,A)) for i in range(7)] for z in Z]
    n10=next(z for z in Z if len(rref([z[1:],n9[1:]],None,mpf(10)**-25)[1])==2); st(S,x10,6,n10,"10'",verbose)
    om=J(v0); n11=ann([v0,s_(v0),s_(s_(v0)),om,s_(om),J(om)],7); assert len(n11)==1; n11=n11[0]; st(S,pos(S,n11,7),7,n11,"11'",verbose); return S,v0
def gpoly(v0):
    """P, M, l0, l1, l2 with s g v0 - 2 g om = (l0 + l1 s) u + l2 J u, g = s^2 - P s + M"""
    om=J(v0); u=J(om); a=add((1,s_(v0)),(-2,om)); L=[s_(a),a,u,s_(u),J(u)]
    x,fr=solve([[pad(f,8)[i] for f in L] for i in range(3,9)],[-pad(s_(s_(a)),8)[i] for i in range(3,9)]); return -x[0],x[1],-x[2],-x[3],-x[4]
def build15(fam,par,hid,order=('w','p','p','w'),swap=False,verbose=True):
    """stages 12'..15': nodes (w, p, p, w) or (w, p, w, p); swap exchanges the two zeros of g"""
    S,v0=build11(fam,par,hid,verbose); P,M,l0,l1,l2=gpoly(v0); r=mp.sqrt(P*P-4*M); p,w=(P+r)/2,(P-r)/2
    if swap: p,w=w,p
    om=J(v0); so=s_(om); u=J(om); su=s_(u); ju=J(u); z=tx(v0,w); y=tx(z,p); B6=[om,so,s_(so),u,su,ju]
    if verbose: print("  zeros of g",mp.nstr(p,15),mp.nstr(w,15),"l",[mp.nstr(t,8) for t in (l0,l1,l2)])
    nu,_=func([om,so,u,v0,s_(v0),s_(s_(v0))],[0,0,0,1,w,w*w],7); st(S,w,7,nu,"12'",verbose)
    nu,_=func(B6+[z,s_(z)],[0]*6+[1,p],8); st(S,p,8,nu,"13'",verbose)
    q=p if order[2]=='p' else w; nu,_=func(B6+[tx(y,q),z],[1,q,q*q,0,0,0,0,0],8); st(S,q,8,nu,"14'",verbose)
    r=w if order[3]=='w' else p; h=tx(om,q); nu,_=func([h,s_(h),u,su,ju,tx(y,r),om,z],[1,r,0,0,0,0,0,0],8); st(S,r,8,nu,"15'",verbose); return S,(v0,om,u,ju,y,p,w,l0,l1,l2)
def row9(S,W):
    """the combination of the rows of 13', 14', 15' that has order 9 (NOTES.md, Section 3); it is added to the rows of S"""
    v0,om,u,ju,b=W[:5]; N=ann([u,s_(u),s_(s_(u)),ju,s_(ju),J(ju),b,s_(b),s_(s_(b))],9); assert len(N)==1; an=N[0]; T=[(f,r) for o,f,r in S.rows if o==8]; assert len(T)==3
    y,fr=solve([[t[0][d] for t in T] for d in range(1,9)],an[1:9]); assert not fr; S.rows.append((9,an,[mp.fsum(y[i]*(T[i][1][k] if k<len(T[i][1]) else 0) for i in range(3)) for k in range(S.n)]))
QUINT={'Ib':[64,-276,384,-89,-160,62],'IIa':[216,-738,723,72,-346,48]}
def root(fam,x0): return mp.findroot(lambda x: mp.polyval(QUINT[fam],x),mpf(x0))
if __name__=='__main__':
    mp.mp.dps=70; hid=[mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]
    for fam,x0 in (('Ib',-.6035),('Ib',.41805),('Ib',1.3753),('IIa',-.6111),('IIa',.1493),('IIa',1.27557)):
        x=root(fam,x0)
        for od in (('w','p','p','w'),('w','p','w','p')):
            for sw in (False,True):
                print("==",fam,mp.nstr(x,20),od,sw)
                try: S,_=build15(fam,x,hid,od,sw,verbose=(not sw)); print("  15 stages BUILT",dims(S,range(5,10)),"max|a|",mp.nstr(max(abs(v) for r in S.A for v in r),4))
                except (ValueError,AssertionError) as e: print("  FAILS",repr(e)[:200])
