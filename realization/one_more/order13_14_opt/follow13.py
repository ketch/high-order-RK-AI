"""Order 13: follow the one-parameter family of each zero found by search13.py in both directions and minimize log10 C14 + penalties.
follow13.py FOLDER OUT MAXA MAXB NSTEP FILE...    (bounds: max|a| <= MAXA, sum|b| <= MAXB, nodes in [-0.001, NHI] with NHI = 1.001; penalties, not strict)"""
import sys,os
args=sys.argv[:]; sys.argv=[args[0],args[1],'1','0','/dev/null']
from search13 import *
sys.argv=['x','1','1','/dev/null']+['0']*9
from family import newt
from ast import literal_eval
def move2(A,al):
    """c_2/c_4 -> al; a_i2 c_2 and the row sums are kept"""
    A=A.copy(); r=A[1,0]/(al*A[3].sum()); A[1,0]/=r; x=A[2:,1].copy(); A[2:,1]=x*r; A[2:,0]-=x*(r-1); return A
def obj(A,b,ma,mb):
    C,e,_,_=norm(A,b,13); c=A.sum(1); o=max(0,float(c.max())-1.001)+max(0,-.001-float(c.min()))
    return np.log10(C)+2*max(0,float(np.log10(abs(A).max()/ma)))+2*max(0,float(np.log10(abs(b).sum()/mb)))+5*o,C
def run(Y,C,ma,mb,nst,T=120):
    Y,C,r,v0,S=newt(Y,C); A,b=tab13(Y,C,.385); best=(obj(A,b,ma,mb)[0],Y,C); first=best[0]; t0=time.time(); cnt=0
    for sg in (1,-1):
        y,c,v=Y.copy(),C,sg*v0; h=.005; last=first; up=0
        for k in range(nst):
            ok_=False
            while h>1e-7:
                try:
                    yn,cn,r,vn,S=newt(y+h*S*v,c)
                    if r<1e-6 and np.linalg.norm((yn-y)/S)<2*h:
                        A,b=tab13(yn,cn,.385); f=obj(A,b,ma,mb)[0]
                        if np.isfinite(f) and abs(f-last)<.5: ok_=True; break
                except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): pass
                h/=3
            if not ok_: break
            cnt+=1; vn=vn if vn@((yn-y)/S)>0 else -vn; y,c,v=yn,cn,vn; h=min(h*(1.6 if abs(f-last)<.1 else .8),.04); last=f
            if f<best[0]: best=(f,y,c)
            if f>best[0]+2.5 or time.time()-t0>T: break
    # fine search around the best point
    f0,y0,c0=best; h=.01
    while h>2e-5:
        imp=False
        for sg in (1,-1):
            try:
                _,_,_,v,S=newt(y0,c0); yn,cn,r,_,_=newt(y0+sg*h*S*v,c0)
                if r>1e-6: continue
                A,b=tab13(yn,cn,.385); f=obj(A,b,ma,mb)[0]
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
            if f<f0-1e-6: f0,y0,c0=f,yn,cn; imp=True; break
        if not imp: h/=2.5
    A,b=tab13(y0,c0,.385); f0,al=min((obj(move2(A,a),b,ma,mb)[0],a) for a in np.arange(.2,.6,.005)); return first,f0,y0,c0,al,move2(A,al),b,cnt
if __name__=='__main__':
    out,ma,mb,nst=args[2],float(args[3]),float(args[4]),int(args[5]); Zs=[]; LIM.update(sep=1e-5,bmax=1e5,bmin=1e-15,lo=-9,hi=9)
    for f in args[6:]:
        for l in open(f):
            s=literal_eval(l)
            if s[0]=='Z':
                try: A,b=tab13(s[2],s[3],.385); Zs.append((obj(A,b,ma,mb)[0],s))
                except (ValueError,ZeroDivisionError): pass
    Zs.sort(key=lambda t:t[0]); done=[]; print('zeros',len(Zs),'start values',' '.join('%.2f'%z[0] for z in Zs[:40]),flush=True)
    for f0,s in Zs:
        try: r=run(np.array(s[2]),s[3],ma,mb,nst)
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError) as e: print('failed',e); continue
        t='start %.3f end %.3f steps %d c2/a %.3f '%(r[0],r[1],r[7],r[4])+line(r[5],r[6],13)+' Y '+' '.join(repr(float(v)) for v in r[2])+' C %r'%float(r[3]); print(t,flush=True); open(out,'a').write(t+'\n')
