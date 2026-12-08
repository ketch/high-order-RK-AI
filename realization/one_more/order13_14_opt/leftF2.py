"""Order 14, right end F2: largest entry of the left half and all fixed nodes, for the linear solutions with nodes in [LO,HI]; one of two solutions that differ by exchange of w2, w3 is kept.
leftF2.py LINSOL OUT LO HI MAXLEFT"""
import sys
from buildF2 import *
H.setdps(30); lo,hi,mx=map(float,sys.argv[3:6]); S=[]
for l in open(sys.argv[1]):
    w=l.split(); Y=[mpf(v) for v in w[1:]]; f=[float(v) for v in Y]
    try: s=setup(Y); A,c,_,_=B.lefthalf([Y[1],0]+Y[2:],s,mpf('0.39'))
    except Exception as e: continue
    nd=[float(v) for v in c]+[float(1-s['c']*v) for v in (1,s['w'],s['wb'],s['cst'][2])]; m=float(max(abs(v) for v in A.ravel()))
    if not (min(nd)>lo and max(nd)<hi and m<mx): continue
    k=(round(f[1],7),tuple(round(v,6) for v in sorted([f[2],f[6]])+[f[3],f[4],f[5],f[7]])); e=[x for x in S if x[0]==k]
    if e and e[0][1]<=m: continue
    if e: S.remove(e[0])
    S.append((k,m,w,nd))
S.sort(key=lambda t:t[1])
with open(sys.argv[2],'w') as o:
    for k,m,w,nd in S: o.write(' '.join(w)+'\n'); print(w[0],'left %.4g'%m,'c %.4f g %.3f'%(1-nd[12],nd[15]),'left nodes',' '.join('%.3f'%v for v in nd[3:12]),'right',' '.join('%.3f'%v for v in nd[12:]))
print(len(S),'solutions')
