"""Numerical test [N] of the stages 12'..15' of orders 7, 8, 8, 8 after I alpha with Sys.stage (real.py).   python3 step1.py"""
import sys; sys.dont_write_bytecode=True
from build_ia import *
mp.mp.dps=60; n=12
def v0_(D): E=-12*(D+1); return [mpf(0),mpf(1),mpf(0),E/6,-E/6,E/20]
def pad(f,m): return list(f[:m+1])+[mpf(0)]*(m+1-len(f))
def add(*cs): m=max(len(f) for _,f in cs); return [mp.fsum(c*(f[i] if i<len(f) else 0) for c,f in cs) for i in range(m)]
def func(conds,vals,j,rnd=None): return solve([pad(f,j)[1:] for f in conds],vals,None,rnd)           # functional on s P_(j-1)
def chk(S,j,x,nu):
    """largest violation of nu(J f) = nu((s-x) f) = 0, f in U(j-1)"""
    return max([abs(app(nu,g)) for f in S.U(j-1) for g in (J(f),tx(f,x))]+[mpf(0)])
def setup(D,w):
    v=v0_(D); om=J(v); u=J(om); so=tx(om,0); z=tx(v,w); B6=[om,so,tx(so,0),u,tx(u,0),J(u)]; sz=tx(z,0); s2z=tx(sz,0)
    # p: on sP_7 modulo B6 the classes of s z, s^2 z are proportional
    x,fr=solve([[f[i] if i<len(f) else mpf(0) for f in B6+[sz]] for i in range(2,9)],pad(s2z,8)[2:9]); p=x[-1]; y=tx(z,p)
    a,_=solve([[f[i] if i<len(f) else mpf(0) for f in B6] for i in range(2,9)],pad(tx(y,0),8)[2:9]); A=lambda q: a[0]+a[1]*q+a[2]*q*q
    return v,om,u,so,z,p,y,B6,A
def run(D,w,node,h):
    v,om,u,so,z,p,y,B6,A=setup(D,w); S=opening(D,h); js=range(5,10); print("D %s w %s: p = %s, A(p) = %s, A(w) = %s"%tuple(mp.nstr(t,12) for t in (D,w,p,A(p),A(w)))); print("  after I alpha",dims(S,js))
    f,_=func([om,so,u,v,tx(v,0),tx(tx(v,0),0)],[0,0,0,1,w,w*w],7); nu=[mpf(0)]+f; print("  12' order 7: conditions",mp.nstr(chk(S,7,w,nu),3)); S.stage(w,7,nu); print("     built",dims(S,js))
    f,_=func(B6+[z,tx(z,0)],[0]*6+[1,p],8); n13=[mpf(0)]+f; print("  13' order 8, node p: conditions",mp.nstr(chk(S,8,p,n13),3)); S.stage(p,8,n13); print("     built",dims(S,js))
    q=p if node=='p' else w
    try:
        # s y - q y = 0, unique modulo n13
        f,_=func(B6+[tx(y,q),z],[1,q,q*q,0,0,0,0,0],8); n14=[mpf(0)]+f; print("  14' order 8, node",node,": conditions",mp.nstr(chk(S,8,q,n14),3)); S.stage(q,8,n14); print("     built",dims(S,js))
    except (ValueError,AssertionError) as e: print("     14' fails:",e); return
    # 15': all nodes r for which a functional exists: zeros of det on U(8)/J U(7)
    U7=S.U(7); U8=S.U(8)
    def mat(r): return [[app_(f,g) for g in U8D] for f in [J(f) for f in U7]+[tx(f,r) for f in U7]]
    piv=[max(range(9),key=lambda i:abs(b[i])) for b in U8]
    def co(f): x,_=solve([[b[i] for b in U8] for i in range(9)],pad(f,8)); return x
    det=lambda r: mp.det(mp.matrix([co(J(f)) for f in U7]+[co(tx(f,r)) for f in U7]))
    xs=[mpf(k) for k in (-1,0,1,2)]; c=mp.lu_solve(mp.matrix([[x**i for i in range(4)] for x in xs]),mp.matrix([det(x) for x in xs])); r=mp.polyroots([c[3],c[2],c[1],c[0]],maxsteps=200,extraprec=200); print("  15' order 8: possible nodes",[mp.nstr(mp.chop(t,mpf(10)**-25),10) for t in r])
    for t in r:
        t=mp.re(t)
        N=null([co(J(f)) for f in U7]+[co(tx(f,t)) for f in U7],6,mpf(10)**-20); 
        x,_=solve([b for b in U8],N[0]); nu=list(x)+[mpf(0)]*0; nu[0]=mpf(0)
        nu,_=solve([b[1:] for b in U8],N[0]); nu=[mpf(0)]+nu
        import copy; T=copy.deepcopy(S)
        for q0 in (p,w):
            if abs(t-q0)<mpf(10)**-18: t=q0
        if abs(t)<mpf(10)**-18: t=mpf(0)
        try: T.stage(t,8,nu); print("     node",mp.nstr(t,8),"built",dims(T,js))
        except (ValueError,AssertionError) as e: print("     node",mp.nstr(t,8),"fails:",e)
if __name__=='__main__':
    h=[mpf(x) for x in ('0.31','0.72','0.23','0.41','0.63')]
    run(mpf('0.7'),mpf('0.45'),'p',h); run(mpf('0.7'),mpf('0.45'),'w',h)
    for node in 'pw':
        k=0
        for D in (mpf('0.7'),mpf('-2.3'),mpf('2.1'),mpf('-0.4')):
            F=lambda w:(lambda t: t[8](t[5] if node=='p' else w))(setup(D,w))
            g=[mpf(i)/40+mpf('0.0037') for i in range(-60,121)]; val=[]
            for w in g:
                try: val.append(F(w))
                except Exception: val.append(None)
            for i in range(len(g)-1):
                if val[i] is None or val[i+1] is None or val[i]*val[i+1]>0: continue
                try: w=mp.findroot(F,(g[i],g[i+1]),solver='anderson',tol=mpf(10)**-100,maxsteps=200,verify=False)
                except Exception: continue
                if abs(F(w))>mpf(10)**-45: continue
                p=setup(D,w)[5]
                if min(abs(p),abs(w),abs(p-w))<1e-9 or abs(p)>50: continue
                print("--- 14' with the node %s: zero of A"%node); run(D,w,node,h); k+=1
                if k>=3: break
            if k>=3: break
