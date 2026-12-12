"""Enclose the two orientations of the certified 47-stage seed."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'cgpt/exact33-34'))
from common import *
DEAD=set(range(22))-{0,13,19,20,21}

def seed(work):
    n=47
    A=[[None]*i for i in range(n)];b=[None]*n
    for line in (work/'seed20.txt').read_text().splitlines():
        t=line.split()
        i=int(t[1])-1; x=R(t[-1]); v=blow(x,R('1e-290')+x.rad())
        if t[0]=='a': A[i][int(t[2])-1]=v
        else:b[i]=v
    for i in DEAD:
        assert b[i].has0()
        b[i]=R(0)
    c=[sum(r,R(0)) for r in A]
    return A,b,c

def reflection(work):
    A,b,c=seed(work); d=len(c)
    # Incremental echelon reduction also bounds roundoff in each pivot.
    # Keep original words so every new pivot has the specified word degree.
    raw=[]; basis=[]; piv=[]; todo=[('',[R(1)]*d)]
    for h in range(19):
        nxt=[]
        for w,col in todo:
            r=col[:]
            for k,u in zip(piv,basis):
                z=r[k]
                r=[a-z*v for a,v in zip(r,u)]
                r[k]=R(0)
            k=max((i for i in range(d) if i not in piv),key=lambda j: abs(real(r[j])))
            if not (r[k].mig()>R('1e-70')):continue
            basis.append([t/r[k] for t in r]);piv.append(k);raw.append(w)
            if len(piv)==d:break
            nxt.append(('A'+w,[dot(a,col[:i]) for i,a in enumerate(A)]))
            nxt.append(('C'+w,[v*x for v,x in zip(col,c)]))
        print('word length',h,'certified rank',len(piv),flush=True)
        if len(piv)==d:break
        todo=nxt
    assert len(raw)==d and max(map(len,raw))<=18
    chk(b[-1]);print('Full word minor:',','.join(w or '1' for w in raw))
if __name__=='__main__':
    setprec(2800);reflection(Path(sys.argv[1]))
