"""max|a|, max|b| for all zeros in a list of grid5.py lines.  sizes.py FILE"""
import sys
from finish import *
out=[]
for l in open(sys.argv[1]):
    if not l.startswith('SOL'): continue
    w=l.split(); ix=int(w[2]); y=w[6:11]
    try: Y,s,y,r,ry,M=refine(ix,y,30); p5=[y[3],y[4],y[0],y[1],y[2]]; e,th,t25=theta(p5,s); A,b,c=B.tableau(Y,p5+[th]); m=max(abs(x) for q in A for x in q)
    except Exception as ex: print('failed',ix,ex); continue
    out.append((float(m),float(max(map(abs,b))),ix,[float(a) for a in y],float(th),float(e),float(min(c)),float(max(c))))
for o in sorted(out): print('max|a| %.4g max|b| %.4g index %d y %s th %.6g residual %.1e nodes [%.3f,%.3f]'%(o[0],o[1],o[2],' '.join('%.15g'%a for a in o[3]),o[4],o[5],o[6],o[7]))
