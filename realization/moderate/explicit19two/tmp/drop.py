# drop.py IN OUT K: remove stage K from a tableau; prints the largest entry a_iK (i > K) and b_K
import sys
from mpmath import mp, mpf, nstr
mp.dps=120; K=int(sys.argv[3]); m=mpf(0); out=open(sys.argv[2],'x'); f=lambda i:i-(i>K)
for l in open(sys.argv[1]):
    w=l.split()
    if w[0]=='a':
        i,j=int(w[1]),int(w[2])
        if i==K: continue
        if j==K: m=max(m,abs(mpf(w[3]))); continue
        out.write('a %d %d %s\n'%(f(i),f(j),w[3]))
    elif w[0]=='b':
        i=int(w[1])
        if i==K: print('b',nstr(mpf(w[2]),3)); continue
        out.write('b %d %s\n'%(f(i),w[2]))
print('max a_iK',nstr(m,3))
