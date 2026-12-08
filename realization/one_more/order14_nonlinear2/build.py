"""Complete tableau (mpmath) of type T2 x (I alpha, F4) from the linear solution Y = (c,e,w3,w0,wp,w1,w2,d,k) and the hidden parameters p = (r2,r3,x6,x8,x10,th)."""
import rhmp as H, linhp as L, numpy as np
from mpmath import mp,mpf,sqrt
KP=[0,1,-27,225,-825,1485,-1287,429]
def wroots(c,de):
    g=lambda w: sum(x*y*c**j for j,(x,y) in enumerate(zip(H.psifun(de,w)*w,KP))); f1,f2,f3=g(mpf(1)),g(mpf(-1)),g(mpf(2)); a1=(f1-f2)/2; s=(f1+f2)/2; a2=(f3-2*a1-s)/3; a0=s-a2; D=sqrt(a1*a1-4*a0*a2); return (-a1+D)/(2*a2),(-a1-D)/(2*a2)
def lin(v,dps):
    """refined linear solution from a row of the log"""
    H.setdps(dps); X=L.start(v); e=min(X[1],key=lambda e:max(abs(x) for x in L.resF4([mpf(y) for y in [X[0],e]+X[2:]]))); return L.newton(L.resF4,[X[0],e]+X[2:])
def setup(Y):
    c,e,w3,w0,wp,w1,w2,d,k=Y; de=-e/12-1; wa,wb=wroots(c,de); nu=L.moments(L.J(L.v0F4(c,e))); x,t=H.leftdata(nu,w3,w0,wp,w1,w2); return dict(c=c,de=de,wa=wa,wb=wb,nu=nu,x=x,t=t)
def lefthalf(Y,S,al):
    c,e,w3,w0,wp,w1,w2,d,k=Y; Z=H.zeros; n=12; A=Z((n,n)); cc=Z(n); R=Z((12,n)); F=Z((12,8)); O=[99,4,3]+[0]*9; be=mpf(1)/2; on=mpf(1)
    g=6*al*be-4*(al+be)+3; a32=1/(8*al); a42=(1-al)*(al+be-1)/(2*al*(be-al)*g); a43=(1-2*al)*(1-al)*(1-be)/(be*(be-al)*g)
    cc[1]=al; cc[2]=be; cc[3]=on; cc[4]=on; A[1,0]=al; A[2,0]=be-a32; A[2,1]=a32; A[3,0]=1-a42-a43; A[3,1]=a42; A[3,2]=a43; A[4,0]=on/6; A[4,2]=on*2/3; A[4,3]=on/6
    A=A*d; cc=cc*d; R[0,0]=on; F[0,0]=on; R[1,4]=on; F[1]=H.jet(d,0,7); R[2]=A[4]; F[2]=np.array([d**(j+1)/(j+1) for j in range(8)],dtype=object); nr=3; r=k/d; a=r**3*(6*r*r-15*r+10); ad=lambda o,x,f: H.add(A,cc,R,F,O,nr,nr+2,o,x,f)
    J0=lambda x:H.jet(x,0,7); t=S['t']
    for o,x,f in ((4,k,H.jet(d,1,7)+(d/k-1)*H.jet(0*on,1,7)),(5,k,J0(k)-a*J0(d)),(5,w0,J0(w0)),(5,wp,J0(wp)),(6,w1,J0(w1)-t[0,3]*J0(w0)-t[1,3]*J0(wp)),(6,w2,J0(w2)-t[0,4]*J0(w0)-t[1,4]*J0(wp)),(7,w3,np.array(S['nu'],dtype=object).copy())): nr=ad(o,x,f)
    return A,cc,R,F
def tableau(Y,p,al=None):
    """ordinary tableau (A,b) as lists"""
    S=setup(Y); al=al or mpf(1)/3; p=[mpf(a) for a in p]; A1,c1,RL,FL=lefthalf(Y,S,al); Ar,cr,R,F,O=H.rhalf(p[:5],S['c'],S['de'],S['wa'],S['wb']); th=p[5]; x,t=S['x'],S['t']
    rho,eta,T,f=H.joindata(cr,R,F,x,t); on=mpf(1); W=[0,7,8,9,10,11]
    V=H.zeros((6,6))
    for j in range(6):
        for k in range(4): V[k,j]=x[j]**k
        V[4,j]=t[0,j]; V[5,j]=t[1,j]
    rows=[]
    for i in range(13):
        h=H.zeros(7)
        for j in range(6): h[j+1]+=f[j,i]/(j+1)                # int_t^1 in t = int_0^s in s
        for k in range(13): h[:6]-=Ar[k,i]*f[:,k]
        rows.append(h)
    u0=H.zeros(7); u0[0]=on
    for i in range(13): u0[:6]-=f[:,i]
    rows.append(u0); B=H.zeros((6,14))
    for i,h in enumerate(rows):
        for k in range(4): B[k,i]=sum(h[j]*H.BE[j,k] for j in range(7))
    g=H.solve(V,B); rF=H.zeros((13,12))
    for q,j in enumerate(W): rF[:,j]=rho[:,q]
    A21=H.zeros((13,12))
    for i in range(13):
        for q,j in enumerate(W): A21[i,j]+=g[q,i]
        for k in range(13): A21[i]+=Ar[k,i]*rF[k]
        for l in range(12): A21[i]-=rF[i,l]*A1[l]
    b1=H.zeros(12)
    for q,j in enumerate(W): b1[j]=g[q,13]
    for i in range(13): b1+=rF[i]
    # mixing of the reflected stages 4, 5
    S5=H.zeros((13,13)); Si=H.zeros((13,13))
    for i in range(13): S5[i,i]=on; Si[i,i]=on
    S5[4,4]=1-th; S5[4,3]=th; Si[4,4]=1/(1-th); Si[4,3]=-th/(1-th); Am=S5.dot(Ar).dot(Si); eta2=eta.dot(Si); A21=Si.T.dot(A21)
    n=25; A=H.zeros((n,n)); A[:12,:12]=A1; et=[on]*12+[eta2[12-i] for i in range(13)]; b=list(b1)+[on]*13
    for i in range(13):
        A[12+i,:12]=A21[12-i]
        for j in range(13): A[12+i,12+j]=Am[12-j,12-i]
    AA=[[A[i,j]*et[j]/et[i] for j in range(i)] for i in range(n)]; return AA,[x*y for x,y in zip(b,et)],list(c1)+[1-cr[12-i] for i in range(13)]
def write(fn,A,b,head,nd=100):
    with open(fn,'w') as f:
        for h in head: f.write('# '+h+'\n')
        for i,r in enumerate(A):
            for j,v in enumerate(r):
                if v!=0: f.write('a %d %d %s\n'%(i+1,j+1,mp.nstr(v,nd,strip_zeros=False,min_fixed=-1,max_fixed=0)))
        for i,v in enumerate(b): f.write('b %d %s\n'%(i+1,mp.nstr(v,nd,strip_zeros=False,min_fixed=-1,max_fixed=0)))
if __name__=='__main__':
    import sys
    v=[v for v in L.load('logs/F4_real_linear.txt') if abs(v['c']-.2938)<1e-3][0]; Y,r,M=lin(v,150); print('linear residual',mp.nstr(r,3)); A,b,c=tableau(Y,['0.37','0.71','0.6','0.3','1.7','0.2']); print('row sums',mp.nstr(max(abs(sum(r)-x) for r,x in zip(A,c)),3),'max a',mp.nstr(max(abs(x) for r in A for x in r),5)); print('c',[mp.nstr(x,6) for x in c]); print('b',[mp.nstr(x,6) for x in b]); write(sys.argv[1],A,b,['test: linear part only'],110)
