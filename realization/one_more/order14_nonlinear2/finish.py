"""From a zero of the five reduced equations to a tableau.  finish.py INDEX x6 x8 x10 u v DIGITS OUT"""
import sys,os,numpy as np
import rhmp as H, build as B
from mpmath import mp,mpf,matrix,lu_solve
H.NB=False; exec(compile(open('dp_src.py').read(),'dp_src.py','exec'),H.__dict__)
def theta(p5,s):
    """mixing parameter from the equation of row phi, i=1; returns th and all twelve residuals (relative)"""
    A,c,R,F,O=H.rhalf(np.array(p5,dtype=object),s['c'],s['de'],s['wa'],s['wb']); rho,eta,T,f=H.joindata(c,R,F,s['x'],s['t']); best=None
    for i in (0,1):
        for a in (8,9,10,7,6):
            r=R[a]; t=T[i]; rest=sum(r[j]*t[j]/eta[j] for j in range(13) if j not in (3,4)); num=r[3]*t[3]+(r[4]*t[4]/eta[4]+rest)*eta[3]; den=r[3]*t[4]+r[4]*t[3]-r[4]*t[4]*eta[3]/eta[4]+r[4]*t[4]+rest*eta[4]
            ph=num/den; th=ph/(1+ph); o=H.zeros(24); H.residual(np.array(list(p5)+[th],dtype=object),s['c'],s['de'],s['wa'],s['wb'],s['x'],s['t'],o); e=max(abs(o[k]/o[12+k]) for k in range(12) if k not in (0,6))
            if best is None or e<best[0]: best=(e,th,max(abs(T[0,0]/eta[0]),abs(T[1,0]/eta[0])))
    return best
def refine(ix,y,dps):
    """linear solution and zero of the five equations to dps digits"""
    l=[l.split() for l in open('linsol.txt')][ix]; Y=None; y=[mpf(a) for a in y]
    for d in (40,dps):
        H.setdps(d+15); Y,r,_=B.L.newton(B.L.resF4,Y or [mpf(a) for a in l[1:]]); s=B.setup(Y)
        g=lambda q: list(H.five(np.array(q[:3],dtype=object),q[3],q[4],s['c'],s['de'],s['wa'],s['wb'],s['x'],s['t'])); y,ry,M=B.L.newton(g,y,it=25)
    return Y,s,y,r,ry,M
if __name__=='__main__':
    ix=int(sys.argv[1]); dps=int(sys.argv[7]); Y,s,y,r,ry,M=refine(ix,sys.argv[2:7],dps); print('linear residual',mp.nstr(r,3),'five equations',mp.nstr(ry,3),'y',[mp.nstr(a,15) for a in y])
    p5=[y[3],y[4],y[0],y[1],y[2]]; e,th,t25=theta(p5,s); print('theta',mp.nstr(th,15),'largest relative residual',mp.nstr(e,3),'t(25)',mp.nstr(t25,3))
    A,b,c=B.tableau(Y,p5+[th]); m=max(abs(x) for q in A for x in q); print('row sums',mp.nstr(max(abs(sum(q)-x) for q,x in zip(A,c)),3),'max|a|',mp.nstr(m,6),'max|b|',mp.nstr(max(map(abs,b)),6)); print('c',[mp.nstr(x,7) for x in c]); print('b',[mp.nstr(x,5) for x in b])
    B.write(sys.argv[8],A,b,['explicit, 25 stages; type T2 x (I alpha, F4), linear solution %d'%ix,'(c,e,w3,w0,wp,w1,w2,d,k) = '+' '.join(mp.nstr(a,40) for a in Y),'(x6,x8,x10,u,v,theta) = '+' '.join(mp.nstr(a,40) for a in y+[th])],110)
