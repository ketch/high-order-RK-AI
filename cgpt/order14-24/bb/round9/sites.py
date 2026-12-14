"""Deterministic source sites and coverage audit. Read only successful job logs."""
import math, re, sys
from fractions import Fraction
from pathlib import Path

def sites():
    for h in range(1,1001):
        for b in range(1,h+1):
            for a in range(-h,h+1):
                if max(abs(a),b)==h and math.gcd(a,b)==1:
                    yield a,b

if __name__=='__main__':
    if sys.argv[1]=='list':
        for i,(a,b) in enumerate(sites()):
            if i>=int(sys.argv[2]):break
            print(a,b)
    elif sys.argv[1]=='audit':
        parts={};rows={}
        for f in sys.argv[2:]:
            for t in Path(f).read_text().splitlines():
                r=re.fullmatch(r'OK (-?\d+/\d+) part (-?\d+)',t)
                if r:
                    x,i=r.groups();i=int(i);assert -1<=i<=3
                    parts.setdefault(Fraction(x),set()).update(range(4) if i<0 else [i])
                r=re.fullmatch(r'verified (-?\d+/\d+) rows \[(\d+),(\d+)\)',t)
                if r:
                    x,l,u=r.groups()
                    assert 0<=int(l)<int(u)<=324
                    rows.setdefault(Fraction(x),set()).update(range(int(l),int(u)))
        full={x for x,s in parts.items() if len(s)==4}
        verified=[sum(i in rows.get(x,set()) for x in full) for i in range(324)]
        print('certified fibres',len(full),'least number of checked sites per row',min(verified))
        assert min(verified)>=343
    else:raise ValueError(sys.argv)

