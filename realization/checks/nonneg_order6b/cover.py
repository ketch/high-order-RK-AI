"""Do the leaves of a certificate file cover the parameter domain? Exact arithmetic (Fraction); only boxes with n >= m may be missing in cases b2, b3.
usage: python3 cover.py case file [file ...].  A box that is not inside one leaf is cut along a face of a leaf that meets its interior."""
import sys
from fractions import Fraction as Fr
def load(files): return [tuple(map(Fr,map(float,l.split()[:8]))) for f in files for l in open(f)]
def cover(case,boxes,lo,hi):
    st=[(tuple(lo),tuple(hi),boxes)]; cnt=0; skipped=0; used=set()
    while st:
        l,h,B=st.pop(); cnt+=1
        B=[b for b in B if all(b[i]<h[i] and b[4+i]>l[i] for i in range(4))]
        c=next((b for b in B if all(b[i]<=l[i] and b[4+i]>=h[i] for i in range(4))),None)
        if c: used.add(c); continue
        if case!='a' and l[2]>=h[1]: skipped+=1; continue
        if not B:
            return False,cnt,skipped,(l,h),len(used)
        # cut where it separates the leaves best
        best=None
        for b in B[:40]:
            for i in range(4):
                for x in (b[i],b[4+i]):
                    if l[i]<x<h[i]:
                        a=sum(q[4+i]<=x for q in B); d=sum(q[i]>=x for q in B); s=min(a,d)
                        if best is None or s>best[0]: best=(s,i,x)
        _,i,x=best; st.append((l,h[:i]+(x,)+h[i+1:],B)); st.append((l[:i]+(x,)+l[i+1:],h,B))
    return True,cnt,skipped,None,len(used)
if __name__=='__main__':
    case=sys.argv[1]; B=load(sys.argv[2:]); lo=(Fr(52001,100000),Fr(0),Fr(0),Fr(0)); hi=(Fr(112703,100000),Fr(1),Fr(1),Fr(1))
    # the domain needed: w in [0.52001, 1.12703] (facts.py: w < 0.5201 is impossible, and w <= 10/(5+sqrt 15) < 1.12703), m, n, t in [0,1]
    ok,cnt,sk,miss,used=cover(case,B,lo,hi); vol=sum((b[4]-b[0])*(b[5]-b[1])*(b[6]-b[2])*(b[7]-b[3]) for b in B)
    print(case,'leaves',len(B),'used',used,'COVERED' if ok else 'NOT COVERED %s'%([[float(x) for x in y] for y in miss],),'boxes',cnt,'missing boxes with n >= m:',sk,'volume of the leaves %.12f'%float(vol))
    # negative control: one leaf removed
    import random; random.seed(1); miss=0; N=20; tried=0
    for k in range(N):
        j=random.randrange(len(B)); b=B[j]
        if case!='a' and b[2]>=b[5]: continue
        tried+=1; miss+= not cover(case,B[:j]+B[j+1:],lo,hi)[0]
    print('   control: one leaf removed, hole found in',miss,'of',tried)
