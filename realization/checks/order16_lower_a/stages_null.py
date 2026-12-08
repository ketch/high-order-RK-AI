# kernel of a matrix modulo P (also contained in stages.py)
def null(M,n,P):
    M=[r[:] for r in M]; piv=[]; i=0
    for c in range(n):
        p=next((r for r in range(i,len(M)) if M[r][c]%P),None)
        if p is None: continue
        M[i],M[p]=M[p],M[i]; iv=pow(M[i][c],-1,P); M[i]=[x*iv%P for x in M[i]]
        for r in range(len(M)):
            if r!=i and M[r][c]: f=M[r][c]; M[r]=[(x-f*y)%P for x,y in zip(M[r],M[i])]
        piv.append(c); i+=1
        if i==len(M): break
    fr=[c for c in range(n) if c not in piv]; B=[]
    for c in fr:
        v=[0]*n; v[c]=1
        for r,q in enumerate(piv): v[q]=-M[r][c]%P
        B.append(v)
    return B
