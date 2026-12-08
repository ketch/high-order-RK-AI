"""Real solutions of the linear part of T2 x (I alpha): along the curve of right halves, solve all equations but one, and look for sign changes of the last one.
Notation: NOTES.md, Section 2.  real.py F4a|S c_min c_max steps out"""
import numpy as np, sys, math
from numba import njit
G=np.array([[math.factorial(i)*math.factorial(j)/math.factorial(i+j+1) for j in range(1,9)] for i in range(1,8)])
@njit(cache=True,error_model='numpy')
def qroots(a,b,c):
    """real roots of a x^2+b x+c (nan if none), continuous labels: -, +"""
    D=b*b-4*a*c
    if D<0: return np.nan,np.nan
    s=math.sqrt(D); return (2*c/(-b-s) if b>0 else (-b+s)/(2*a)) if (b>0 or a!=0) else np.nan, ((-b-s)/(2*a) if b>0 and a!=0 else (2*c/(-b+s) if b<=0 else np.nan))
@njit(cache=True,error_model='numpy')
def planeF4a(c,br):
    """U (2 x 6, coefficients of s^1..s^6) for the branch br = 0..3; second result: de, w"""
    U=np.full((2,6),np.nan); x=c*c*(225-c*(3300-c*(14850-c*(25740-15015*c))))   # 15015c^6-25740c^5+14850c^4-3300c^3+225c^2
    r=qroots(2.,2.+225*c*c,x); d=r[br&1]
    if not np.isfinite(d): return U,d,d
    A=c*c*(2700*(d+1)-c*(59400-c*(356400-c*(772200-540540*c)))); B=c*(-648*d*(d+1)-c*c*(19800*(d+1)-c*(178200-c*(463320-360360*c))))
    # n2*w = 24b d^2 w+12 b d w+12 b d-12 b w+12 b-84 d^2 k w-24 d^2 k-96 d k w-12 d k-12 k w+12 k ;  b=(d+1)w-1, k=1-w ;  (bA+kB)w+n2 w = 0
    def f(w): 
        b=(d+1)*w-1; k=1-w
        return (b*A+k*B)*w+b*(24*d*d*w+12*d*w+12*d-12*w+12)-k*(84*d*d*w+24*d*d+96*d*w+12*d+12*w-12)
    f0=f(0.); f1=f(1.); f2=f(-1.); a2=(f1+f2)/2-f0; a1=(f1-f2)/2
    r=qroots(a2,a1,f0); w=r[br>>1]                                       # f0 should vanish: one root 0
    if abs(f0)<1e-9*(abs(a1)+abs(a2)+1e-300): w=-a1/a2 if (br>>1)==0 else np.nan
    if not np.isfinite(w): return U,d,w
    b=(d+1)*w-1; k=1-w; n2w=b*(24*d*d*w+12*d*w+12*d-12*w+12)-k*(84*d*d*w+24*d*d+96*d*w+12*d+12*w-12); n2=n2w/w; n=12*d*(d+1)
    # psi = 2b D3_1+(b+k)D4_1+2bd D3_0+k d D4_0+k n D2_0+n2 D1_0
    psi=np.zeros(7)
    for j in range(1,8): psi[j-1]=2*b*j*(j-1)*(j-2)+(b+k)*j*(j-1)*(j-2)*(j-3)
    psi[0]+=n2; psi[1]+=2*k*n; psi[2]+=12*b*d; psi[3]+=24*k*d
    Y=np.zeros((3,6)); e=d+1
    Y[0,0]=2; Y[0,1]=6; Y[0,2]=-4*e; Y[0,3]=e; Y[1,0]=5; Y[1,1]=20; Y[1,2]=-10*e; Y[1,4]=e; Y[2,0]=10; Y[2,1]=45; Y[2,2]=-20*e; Y[2,5]=e
    v=Y@psi[:6]; m=0
    for i in range(3):
        if abs(v[i])>abs(v[m]): m=i
    q=0
    for i in range(3):
        if i!=m:
            U[q]=Y[i]-Y[m]*(v[i]/v[m])
            for j in range(6): U[q,j]/=c**(j+1)
            U[q]/=np.sqrt(np.sum(U[q]**2)); q+=1
    return U,d,w
@njit(cache=True,error_model='numpy')
def det4(M):
    return np.linalg.det(M)
@njit(cache=True,error_model='numpy')
def orderseven(U,out):
    """the two weights n = U0+o U1: moments n[0..6] (t^1..t^7); returns count; out: 2 x 9 (o, w4, moments)"""
    M=U.copy()@np.ascontiguousarray(G[:6,:7]); n1=M[0]; n2=M[1]; 
    def J(n): return np.array([n[j+1]/(j+2) for j in range(6)])
    def T(n): return n[1:7].copy()
    D=np.array([math.sqrt(2.*j+3) for j in range(6)])
    A=np.empty((6,6)); A[0]=n1[:6]; A[1]=n2[:6]; A[2]=T(n1); A[3]=T(n2); A[4]=J(n1); A[5]=J(n2)
    u,s,vt=np.linalg.svd(A*D); B=vt[:4].copy()
    def P(v): return B@(v*D)
    def f(o): 
        S=np.empty((4,4)); n=n1+o*n2; S[0]=P(n[:6]); S[1]=P(J(n)); S[2]=P(T(n)); S[3]=P(J(n2)); return np.linalg.det(S)
    f0=f(0.); fp=f(1.); fm=f(-1.); r=qroots((fp+fm)/2-f0,(fp-fm)/2,f0); k=0
    for i in range(2):
        out[i]=np.nan
        if np.isfinite(r[i]):
            o=r[i]; n=n1+o*n2; e=n2; S=np.empty((4,4)); S[0]=P(n[:6]); S[1]=P(J(n)); S[2]=P(T(n)); S[3]=P(e[:6]); out[i,0]=o; a=np.linalg.solve(S.T,P(T(e))); out[i,1]=a[3]; out[i,2:9]=n/np.sqrt(np.sum(n**2)); k+=1
    return s[4]/s[3]
@njit(cache=True,error_model='numpy')
def piw(n,w3,pi):
    """monic quartic Pi (pi[0..3]) orthogonal to <nJ, n(t-w3)>"""
    L=np.empty((4,4)); r=np.empty(4)
    for e in range(2):
        for i in range(5):
            m=i+e      # index of t^(i+1+e) among 0..6
            a=n[m+1]/(m+2); b=n[m+1]-w3*n[m]
            if i<4: L[2*e,i]=a; L[2*e+1,i]=b
            else: r[2*e]=-a; r[2*e+1]=-b
    pi[:]=np.linalg.solve(L,r)
@njit(cache=True,error_model='numpy')
def w3ofy(n,y):
    """w3 with Pi(y)=0: the 4 x 4 determinant of the equations for (t-y)(cubic) is quadratic in w3"""
    def det(w3):
        M=np.empty((4,4))
        for e in range(2):
            for i in range(4):      # (t-y) t^i t^(1+e)
                m=i+e; M[2*e,i]=n[m+2]/(m+3)-y*n[m+1]/(m+2); M[2*e+1,i]=(n[m+2]-w3*n[m+1])-y*(n[m+1]-w3*n[m])
        return np.linalg.det(M)
    f0=det(0.); fp=det(1.); fm=det(-1.); return qroots((fp+fm)/2-f0,(fp-fm)/2,f0)
@njit(cache=True,error_model='numpy')
def cubic(n,y,w3,cu):
    """cubic factor: coefficients cu[0..3] (normalized) with (t-y)cu t^(1+e) killed by <nJ, n(t-w3)>"""
    M=np.empty((4,4))
    for e in range(2):
        for i in range(4): m=i+e; M[2*e,i]=n[m+2]/(m+3)-y*n[m+1]/(m+2); M[2*e+1,i]=(n[m+2]-w3*n[m+1])-y*(n[m+1]-w3*n[m])
    # null vector: cofactors of the best row
    u,s,vt=np.linalg.svd(M); cu[:]=vt[3]; return s[3]/s[2]
@njit(cache=True,error_model='numpy')
def EA(n,y,w3,cu):
    """det of p_i J(t cu t^e), e=0,1"""
    R=np.empty((2,2))
    for e in range(2):
        a=b=0.
        for i in range(4):     # J t^(i+1+e) = t^(i+2+e)/(i+2+e)
            m=i+1+e; f=cu[i]/(i+2+e); a+=f*n[m+1]/(m+2); b+=f*(n[m+1]-w3*n[m])
        R[0,e]=a; R[1,e]=b
    return (R[0,0]*R[1,1]-R[0,1]*R[1,0])/(math.sqrt(R[0,0]**2+R[0,1]**2)*math.sqrt(R[1,0]**2+R[1,1]**2)+1e-300)
@njit(cache=True,error_model='numpy')
def kof(d,w): return (w**3/5-1.5*d*w*w/4+d*d*w/6)/(w*w/4-.5*d*w+d*d/4)
@njit(cache=True,error_model='numpy')
def Gspace(n,w3,w0,wp,w1,w2,g):
    """g: 2 x 6 coefficients (t^0..t^5) of the basis of G = {t(t-w0)(t-wp)P_2 : L1 J = 0}"""
    # L1 = e2 q1 - e1 q2 kills a=t(t-w0)(t-wp)(t-w1)
    c3=np.array([-w0*wp*w1,w0*wp+w0*w1+wp*w1,-(w0+wp+w1),1.]); e1=e2=0.
    for i in range(4): e1+=c3[i]*n[i+1]/(i+2); e2+=c3[i]*(n[i+1]-w3*n[i])
    h=math.sqrt(e1*e1+e2*e2); e1/=h; e2/=h; l=np.zeros(7)      # l[j]: L1(t^(j+1)), j=0..5
    for j in range(6): l[j]=e2*n[j+1]/(j+2)-e1*(n[j+1]-w3*n[j])
    c2=np.array([w0*wp,-(w0+wp),1.]); v=np.zeros(3)
    for k in range(3):
        for i in range(3): m=i+1+k; v[k]+=c2[i]/(m+1)*l[m]       # J t^m = t^(m+1)/(m+1) -> index m
    g[:]=0
    for i in range(3): g[0,1+i]+=v[1]*c2[i]; g[0,2+i]-=v[0]*c2[i]; g[1,1+i]+=v[2]*c2[i]; g[1,3+i]-=v[0]*c2[i]
    s=math.sqrt(np.sum(v**2)); g/=s
@njit(cache=True,error_model='numpy')
def ev6(g,x):
    s=0.
    for i in range(5,-1,-1): s=s*x+g[i]
    return s
@njit(cache=True,error_model='numpy')
def F3(n,w3,w0,wp,w1,w2,d):
    """third combination, g3 = v2 b1 - v1 b2 (the first two are dependent if v0 = 0)"""
    g=np.empty((2,6)); c3=np.array([-w0*wp*w1,w0*wp+w0*w1+wp*w1,-(w0+wp+w1),1.]); e1=e2=0.
    for i in range(4): e1+=c3[i]*n[i+1]/(i+2); e2+=c3[i]*(n[i+1]-w3*n[i])
    h=math.sqrt(e1*e1+e2*e2); e1/=h; e2/=h; l=np.zeros(7)
    for j in range(6): l[j]=e2*n[j+1]/(j+2)-e1*(n[j+1]-w3*n[j])
    c2=np.array([w0*wp,-(w0+wp),1.]); v=np.zeros(3)
    for k in range(3):
        for i in range(3): m=i+1+k; v[k]+=c2[i]/(m+1)*l[m]
    g[:]=0
    for i in range(3): g[0,2+i]+=v[2]*c2[i]; g[0,3+i]-=v[1]*c2[i]
    g/=math.sqrt(np.sum(v**2)); k=kof(d,w0); r=k/d; a=r**3*(6*r*r-15*r+10); return (ev6(g[0],k)-a*ev6(g[0],d))/(1+abs(d)**5+abs(k)**5),v[0]/math.sqrt(np.sum(v**2))
@njit(cache=True,error_model='numpy')
def FG(g,d,w0):
    k=kof(d,w0); r=k/d; a=r**3*(6*r*r-15*r+10); return ev6(g[0],k)-a*ev6(g[0],d),ev6(g[1],k)-a*ev6(g[1],d),k
@njit(cache=True,error_model='numpy')
def level(U,old,tag,c,ygrid,dgrid,out,cnt):
    """all solutions of all equations but F2=0 for the plane U.  out rows: c,tag,io,sg,w4,w3,w2,w0,wp,w1,d,k,F1slope,F2"""
    O=np.empty((2,9)); rk=orderseven(U,O); cu=np.empty(4); g=np.empty((2,6))
    for io in range(2):
        if not np.isfinite(O[io,0]): continue
        if abs(O[io,1]-old)<1e-6: continue                          # node of stage 12': not semisimple
        n=O[io,2:9].copy()
        for sg in range(2):
            last=np.nan; ylast=0.; wl=0.
            for iy in range(len(ygrid)):
                y=ygrid[iy]; w3=w3ofy(n,y)[sg]
                if not np.isfinite(w3): last=np.nan; continue
                cubic(n,y,w3,cu)
                if cu[3]<0: cu=-cu
                v=EA(n,y,w3,cu)
                if np.isfinite(last) and v*last<0 and abs(w3-wl)<.2*(1+abs(w3)):
                    a,b=ylast,y; fa=last
                    for _ in range(60):
                        m=(a+b)/2; w=w3ofy(n,m)[sg]
                        if not np.isfinite(w): break
                        cubic(n,m,w,cu)
                        if cu[3]<0: cu=-cu
                        fm=EA(n,m,w,cu)
                        if fm*fa<=0: b=m
                        else: a=m; fa=fm
                    ym=(a+b)/2; w=w3ofy(n,ym)[sg]
                    if np.isfinite(w) and abs(w-old)>1e-5 and abs(w-O[io,1])>1e-5 and abs(w-ym)>1e-5:     # excluded: w3 = w2, w3 = node of stage 12' or 13'
                        cubic(n,ym,w,cu)
                        if cu[3]<0: cu=-cu
                        if abs(EA(n,ym,w,cu))<1e-5: cnt=left(n,tag,c,io,sg,O[io,1],w,ym,cu,g,dgrid,out,cnt)
                    cubic(n,y,w3,cu)
                last=v; ylast=y; wl=w3
    return cnt
@njit(cache=True,error_model='numpy')
def realcubic(cu):
    a=cu[2]/cu[3]; b=cu[1]/cu[3]; c=cu[0]/cu[3]; p=b-a*a/3; q=2*a**3/27-a*b/3+c; D=-4*p**3-27*q*q; r=np.full(3,np.nan)
    if D<=0: return r
    m=2*math.sqrt(-p/3); th=math.acos(max(-1.,min(1.,3*q/(p*m))))/3
    for k in range(3): r[k]=m*math.cos(th-2*math.pi*k/3)-a/3
    for k in range(3):
        for _ in range(3): x=r[k]; f=((cu[3]*x+cu[2])*x+cu[1])*x+cu[0]; df=(3*cu[3]*x+2*cu[2])*x+cu[1]; r[k]=x-f/df
    return r
@njit(cache=True,error_model='numpy')
def left(n,tag,c,io,sg,w4,w3,w2,cu,g,dgrid,out,cnt):
    r=realcubic(cu)
    if not np.isfinite(r[0]): return cnt
    for i in range(3):
        for j in range(3):
            if i==j: continue
            w0,wp,w1=r[i],r[j],r[3-i-j]; Gspace(n,w3,w0,wp,w1,w2,g); la=np.nan; dl=0.; kl=0.
            for x in dgrid:
                d=x*w0; f1,f2,k=FG(g,d,w0); f1/= (1+abs(d)**5+abs(k)**5)
                if np.isfinite(la) and f1*la<0 and abs(k-kl)<.3*(abs(w0)+abs(k)):
                    a,b=dl,d; fa=la
                    for _ in range(60):
                        m=(a+b)/2; fm=FG(g,m,w0)[0]
                        if fm*fa<=0: b=m
                        else: a=m; fa=fm
                    f1m,f2m,km=FG(g,(a+b)/2,w0); dm=(a+b)/2
                    if abs(km-dm)>1e-4*abs(w0) and abs(km-w0)>1e-4*abs(w0) and abs(dm-w0)>1e-4*abs(w0) and abs(km)>1e-4*abs(w0) and abs(dm)>1e-4*abs(w0):
                        if cnt<len(out): out[cnt]=np.array([c,tag,io,sg,w4,w3,w2,w0,wp,w1,dm,km,f2m/(1e-300+abs(ev6(g[1],km))+abs(f2m-ev6(g[1],km))),0.]); cnt+=1
                la=f1; dl=d; kl=k
    return cnt
def grid(n,a=1.): 
    x=np.tan(np.linspace(-np.pi/2,np.pi/2,n+2)[1:-1]+1e-5)*a+.37; return x
def newton_refine(sol,fun): pass
if __name__=='__main__':
    typ=sys.argv[1]; cs=np.linspace(float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])); yg=np.unique(np.concatenate([np.linspace(-1.5,2.5,1200),grid(400)])); dg=np.unique(np.concatenate([np.linspace(-4.0017,6.0031,700),grid(150,2.)])); rows=[]; buf=np.empty((20000,14))
    for c in cs:
        for br in range(2):
            U,d,w=planeF4a(c,br)
            if not np.all(np.isfinite(U)): continue
            k=level(U,1-c*w,br,c,yg,dg,buf,0); rows.append(np.hstack([buf[:k].copy(),np.full((k,1),d),np.full((k,1),w)]))
    R=np.vstack(rows) if rows else np.zeros((0,16)); np.save(sys.argv[5],R); print(typ,'c values',len(cs),'points',len(R))
