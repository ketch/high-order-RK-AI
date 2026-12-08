"""Lists the zeros found by efast.py (files given as arguments), refined, with the largest coefficient; distinct components only by parameters."""
import sys; files=sys.argv[1:]; from ast import literal_eval
from family import *
np.set_printoptions(linewidth=230,precision=6,suppress=True); LIM.update(sep=1e-5,bmax=1e5,bmin=1e-15,lo=-9,hi=9); R=[]
for f in files:
    for l in open(f):
        s=literal_eval(l)
        if s[0]>1e-4: continue
        Y,C,r,v,S=newt(np.array(s[1]),s[2]); R.append((size(Y,C,(.15,1/3,.7)),r,list(map(float,Y)),float(C)))
R.sort()
for r in R: print('size %.4g c2/a %.2f entry %s max|b| %.3g c in [%.2f,%.2f]'%r[0],'res %.0e'%r[1],'C',r[3],'Y',' '.join(repr(v) for v in r[2]))
