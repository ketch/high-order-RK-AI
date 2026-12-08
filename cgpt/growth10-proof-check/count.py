"""Integer budget feasibility for the two ends. N is an input from the checked step-two result."""
import sys
from pathlib import Path
from functools import lru_cache
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/"realization/checks/step_two"))
from count_own import better
# Conservative truncation: omitting a pair restriction only weakens a lower bound.
caps={(u,v):better(u,v) for u in range(2,6) for v in range(2,10) if u+v<=10}
print("old pair cutoffs below 49", {ij:n for ij,n in caps.items() if n<49})
@lru_cache(None)
def end(start,stop,threshold,base9):
    # Bit d of states[g] means there is an admissible prefix ending with g and dimension d.
    st={a:1<<(start+a) for a in range(2,11)}
    for k in range(5,stop-1):
        ns={}
        for v in range(2,11):
            bits=0
            for u,b in st.items():
                if (u==v==2 and k>=threshold) or k>caps.get((u,v),999):continue
                if k>(u+v)**2+3*(u+v):continue
                bits|=b<<v
            if k==7 and base9:bits &= -1<<14
            ns[v]=bits
        st=ns
    return min((b&-b).bit_length()-1 for b in st.values() if b)
def both(p,k):
    q=p//2
    L=lambda a,b:end(a,b,k,p>=18)
    c=q+1+L(5,q)
    return c+ (L(5,q-1) if p%2==0 else min(1+L(5,q),L(7 if p>=18 else 6,q)))
old={int(p):int(n) for p,n in (line.split() for line in (root/'figures/lower_bounds_100.txt').read_text().splitlines() if not line.startswith('#'))}
print("order baseline k>=10 k>=9")
for p in range(1,101):
    if p<17:
        print(p,*(3*[(old[p] if p>=12 else (1,2,3,4,6,7,9,11,13,15,17)[p-1])]));continue
    result=[both(p,k) for k in (101,10,9)]
    assert old[p]==result[0]
    print(p,*result)
