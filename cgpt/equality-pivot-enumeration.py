"""Enumerate necessary ordered left/right pivot patterns, with 1-based indices."""
from collections import Counter
from itertools import product
import sympy as sp
from math import factorial

def prove_generation(k):
    def matrix(offset, coefficient):
        return sp.Matrix(k,k,lambda i,j: sp.Rational(
            factorial(i+1)*factorial(j+1)*coefficient(j),factorial(i+j+3+offset)))
    gram = matrix(0,lambda j:1)
    ops = [gram.inv()*matrix(1,f) for f in (lambda j:j+2,lambda j:1)]
    level = [sp.eye(k)]
    words = level.copy()
    while level and len(words)<k*k:
        new = [w*a for w in level for a in ops]
        block = sp.Matrix.hstack(*(w.reshape(k*k,1) for w in words+new))
        pivots = block.rref()[1]
        level = [new[i-len(words)] for i in pivots if i>=len(words)]
        words += level
    assert len(words)==k*k

def mask(indices):
    return sum(1<<(i-1) for i in indices)

def reverse(x,n):
    return int(format(x,f'0{n}b')[::-1],2)

def choices(n,order):
    fixed = set(range(2,7))
    for t in range(8,n):
        mid = fixed|{7,t}
        if order==12:
            yield (t,),mask(fixed),mask(mid)
            continue
        gap = next(i for i in range(2,n+1) if i not in mid)
        for z in range(max(t,gap)+1,n):
            yield (t,z),mask(mid),mask(mid|{gap,z})

def enumerate_patterns(n,order,k):
    universe = (1<<n)-1
    counts=Counter(); central=Counter(); surviving=[]
    for (ids,f,g),(js,r0,h0) in product(choices(n,order),repeat=2):
        r,h = reverse(r0,n),reverse(h0,n)
        # E_k is the complement of reverse F_(k+1) and the last stage.
        E = universe ^ (h | (1<<(n-1)))
        R = universe ^ (g | 1)
        if f & ~E or r & ~R: continue
        counts['counts only']+=1
        D,H=E^f,R^r
        valid=True
        for i in range(1,n):
            prefix=(1<<i)-1
            u=(D & ~prefix).bit_count()
            v=(H & prefix).bit_count()
            if u+v>k or (u and v and u+v==k):
                valid=False; break
        if not valid:continue
        counts['after invariant-space test']+=1
        surviving.append((ids,js))
        i=n//2; prefix=(1<<i)-1
        central[( (D & ~prefix).bit_count(), (H & prefix).bit_count())]+=1
    print(order,counts,sorted(central.items()))
    return surviving

if __name__=='__main__':
    for k,n in [(5,19),(6,24)]:
        prove_generation(k)
        patterns=enumerate_patterns(n,2*k+2,k)
        print('survivors',patterns[:8])
