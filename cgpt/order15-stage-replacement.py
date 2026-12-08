"""Filter rooted forests and one-hole output contexts, using high precision."""
from pathlib import Path
import sys
from mpmath import mp

mp.dps = 85
TOL = mp.mpf('1e-52')
def read(path):
    lines = [l.split() for l in Path(path).read_text().splitlines() if l.startswith(('a ', 'b '))]
    n = max(int(l[1]) for l in lines)
    A,b = mp.matrix(n), mp.matrix(n,1)
    for l in lines:
        i = int(l[1])-1
        if l[0]=='b': b[i] = mp.mpf(l[-1])
        else: A[i,int(l[2])-1] = mp.mpf(l[-1])
    return A,b

def extend(vector, basis):
    v = vector.copy()
    for j,w in basis: v -= v[j]*w
    j = max(range(v.rows),key=lambda i: abs(v[i]))
    if abs(v[j]) < TOL*max(1,mp.norm(vector,mp.inf)): return False
    basis.append((j,v/v[j]))
    return True

def mul(x,y): return mp.matrix([a*b for a,b in zip(x,y)])

def profiles(A,b,p):
    n = A.rows
    cols,rows,forests,contexts = [],[],[],[]
    for d in range(p):
        new = []
        def col(v):
            if extend(v,cols): new.append(cols[-1][1])
        if d==0: col(mp.matrix([1]*n))
        else:
            for v in forests[d-1]: col(A*v)
            for j in range(1,d//2+1):
                for f in forests[j]:
                    for g in forests[d-j]: col(mul(f,g))
        forests.append(new)
        new = []
        def row(v):
            if extend(v,rows): new.append(rows[-1][1])
        if d==0: row(b)
        for j in range(d):
            for r in contexts[j]:
                for f in forests[d-1-j]: row(A.T*mul(r,f))
        contexts.append(new)
    return forests,contexts

def report(path,p=15):
    A,b = read(path)
    F,R = profiles(A,b,p)
    print('new forest dimensions:',list(map(len,F)))
    print('new context dimensions:',list(map(len,R)))
    prefix = []
    born = [p]*A.rows
    # Prefix dependence is read from first-nonzero pivots of the forest columns.
    for d,L in enumerate(F):
        for f in L:
            v=f.copy()
            for j,w in sorted(prefix,key=lambda q:q[0]): v-=v[j]*w
            j=next((j for j in range(A.rows) if abs(v[j])>TOL),None)
            if j is None: continue
            prefix.append((j,v/v[j]))
            born[j]=d
    scores=[]
    for i in range(1,A.rows):
        obs=next((d for d,L in enumerate(R) if any(abs(r[i])>TOL for r in L)),p)
        scores.append((born[i]+obs,i+1,born[i],obs))
    print('highest guaranteed order from single-insertion test (incidental cancellation untested):')
    for score,i,d,obs in sorted(scores,reverse=True)[:12]: print(i,d,obs,score)
if __name__=='__main__': report(sys.argv[1])
