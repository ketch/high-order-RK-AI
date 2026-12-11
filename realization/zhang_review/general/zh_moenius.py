# Reimplementation (own code) of the finite lower-bound formulas in Zhang's archive,
# external/RKResearch/ai-generated/research/moenius-asymptotic-lower-refinement/README.md:
# 1+S(p), 3+S(p), the 'further finite refinement' and the explicit-only refinement.
# Reproduces the stated values 858 and 863 at p = 256. Run: python3 zh_moenius.py
import math
def G(N):
    g=0
    while (2*g+3)*(2*g+1) < N: g+=1
    return g
def S(p): return sum(G(min(j+1,p-j)) for j in range(0,p-1))
def explicit_refined(p):
    # explicit-only refinement as described: m_j=min(j+1,p-j), except if m_j>j and 2m_j>p take m_j=j
    ms=[]
    for j in range(0,p):
        m=min(j+1,p-j)
        if m>j and 2*m>p: m=j
        ms.append(m)
    best=0
    for J in range(0,p):
        val=ms[J]+1+sum(G(ms[j]+1) for j in range(J))
        best=max(best,val)
    return best
def general_refined(p):
    ms=[]
    for j in range(0,p):
        if j+1<=(p-1)//2: m=min(j+1,p-1-j)
        else: m=min(j,p-1-j)
        ms.append(m)
    return max(ms[J]+1+sum(G(ms[j]+1) for j in range(J)) for J in range(p))
for p in [20,32,40,60,100,141,256,500,1000]:
    print(p, 1+S(p), 3+S(p) if p>=5 else None, general_refined(p), explicit_refined(p), round(p**1.5/5,1))
