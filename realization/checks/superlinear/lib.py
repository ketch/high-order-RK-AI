"""Exact linear algebra mod a prime, and the block statements of superlinear/general/NOTES.md from the definitions.
A column x with polynomial P is stored as the row vector [x | coefficients of P]."""
import numpy as np
BIG=2**31-1
def echelon(M,p):
    M=np.array(M,dtype=np.int64)%p; piv=[]; r=0
    if M.size==0: return M,piv
    for c in range(M.shape[1]):
        if r==M.shape[0]: break
        nz=np.flatnonzero(M[r:,c])
        if nz.size==0: continue
        i=r+nz[0]
        if i!=r: M[[r,i]]=M[[i,r]]
        M[r,c:]=M[r,c:]*pow(int(M[r,c]),-1,p)%p
        rows=r+1+np.flatnonzero(M[r+1:,c])
        if rows.size: M[rows,c:]=(M[rows,c:]-M[rows,c][:,None]*M[r,c:][None,:]%p)%p
        piv.append(c); r+=1
    return M[:r],piv
def rank(M,p): return len(echelon(M,p)[1]) if np.size(M) else 0
def matmul(X,Y,p):
    X=np.asarray(X)%p; Y=np.asarray(Y)%p; a=X>>16; b=X&65535      # split: entries < 2^31, at most 2^15 terms
    return (((a@(Y>>16)%p)*(2**32%p)+(a@(Y&65535)%p+b@(Y>>16)%p)%p*65536+b@(Y&65535)%p)%p) if p>2**20 else X@Y%p
def filtration(A,C,z,p,K):
    """lists xE[i]: echelon basis of E_i (x first), F[i]: echelon basis of F_i, for i up to the last degree kmax<=K
    for which polynomials are well defined; kmax decided by: no element (0,P) with P!=0."""
    n=len(z); A=np.asarray(A,dtype=np.int64)%p; C=np.asarray(C,dtype=np.int64)%p
    inv=[0]+[pow(i,-1,p) for i in range(1,K+2)]
    v=np.zeros((1,n+K+1),dtype=np.int64); v[0,:n]=np.asarray(z)%p; v[0,n]=1
    cur=v; E=[];F=[];pE=[];pF=[]
    for k in range(K+1):
        if k:
            X=cur[:,:n]; P=cur[:,n:]
            assert not P[:,K].any()
            JP=np.zeros_like(P); JP[:,1:]=P[:,:-1]*np.array(inv[1:K+1])%p
            tP=np.zeros_like(P); tP[:,1:]=P[:,:-1]
            cur=np.vstack([cur,np.hstack([matmul(X,A.T,p),JP]),np.hstack([matmul(X,C.T,p),tP])])
        cur,pv=echelon(cur,p)
        if pv and pv[-1]>=n: break                   # a zero column with a nonzero polynomial
        G,pg=echelon(np.hstack([cur[:,n:],cur[:,:n]]),p)
        keep=[i for i,c in enumerate(pg) if c>=K+1]
        E.append(cur); pE.append(pv); F.append(G[keep][:,K+1:]); pF.append([pg[i]-K-1 for i in keep])
        assert len(pv)==k+1+len(keep)                # dim E = k+1+dim F
    return dict(E=E,F=F,pE=pE,pF=pF,kmax=len(E)-1,n=n,K=K,A=A,C=C,p=p,inv=inv)
def tail(M,piv,s): return M[[i for i,c in enumerate(piv) if c>=s]]        # elements vanishing at 0-based stages < s
def analyze(S,diag=True,heavy=True,quiet=False):
    """check every statement in the proofs of Theorems 1 and 2. Returns list of (theorem, j, growth, sizes |D cap I| with f)."""
    p,n,K,A,C=S['p'],S['n'],S['K'],S['A'],S['C']; E,F=S['E'],S['F']; out=[]
    pE=[set(x) for x in S['pE']]; pF=[set(x) for x in S['pF']]
    def within(X,G):                                  # rows of X in row space of G
        return rank(np.vstack([G,X]),p)==rank(G,p) if X.size else True
    def alpha(i,s): return sum(c>=s for c in pE[i])-sum(c>=s for c in pF[i])
    for step in (2,1):
        for j in range(0,S['kmax']-step+1):
            assert pE[j]<=pE[j+step] and pF[j]<=pF[j+step] and pF[j]<=pE[j]
            D=pE[j]-pF[j]; assert len(D)==j+1
            NE=pE[j+step]-pE[j]; NF=pF[j+step]-pF[j]; g=len(NF); assert len(NE)==g+step
            cuts=sorted(NE|NF); iv=list(zip([0]+[c+1 for c in cuts],cuts+[n]))    # 0-based half-open [s,e)
            a=len(NF-NE); assert not D&NE and len(D&(NF|NE))==a
            stats=[]; sumf=0; sumy=0
            if step==1:                                # Y = {x in E_j: Ax, Cx in E_j}
                B=E[j]; X=B[:,:n]; m=len(B)
                im=np.hstack([matmul(X,A.T,p),matmul(X,C.T,p)])
                Z=np.zeros_like(X)
                M=np.vstack([np.hstack([im,np.eye(m,dtype=np.int64)]),
                             np.hstack([X,Z,np.zeros((m,m),dtype=np.int64)]),np.hstack([Z,X,np.zeros((m,m),dtype=np.int64)])])
                # put E_j + E_j first so that remainders are visible: eliminate and keep rows with zero image part
                R,pv=echelon(M,p); co=R[[i for i,c in enumerate(pv) if c>=2*n]][:,2*n:]
                Y,pY=echelon(matmul(co,X,p),p) if co.size else (X[:0],[])
                assert len(pE[j])-len(pY)<=2*(g+1)
            for s,e in iv:
                f=alpha(j+step,s)-alpha(j,s); assert f>=0 and f==sum(c>=s for c in NE)-sum(c>=s for c in NF)
                d=sum(s<=c<e for c in D); sumf+=f; stats.append((d,f))
                if step==1: y=sum(s<=c<e for c in set(pY)^pE[j]); sumy+=y
                if diag:
                    if step==2:
                        assert d<=f,("CLAIM FAILS",j,s,e,d,f)
                        assert d<=max(f-1,0) and (f>=2 or alpha(j,s)==0),("STRICT CLAIM FAILS",j,s,e,d,f)   # improvement in CHECK.md
                    else: assert d<=2*(y+1)*f,("THM 2 BLOCK FAILS",j,s,e,d,f,y)
                if not heavy or e<=s: continue
                Ej=tail(E[j],S['pE'][j],s); Eh=tail(E[j+step],S['pE'][j+step],s)
                Fj=tail(F[j],S['pF'][j],s); Fh=tail(F[j+step],S['pF'][j+step],s)
                R=Ej[:,s:e]; G=Fh[:,s:e]
                assert within(Eh[:,s:e],R) and within(G,Fj[:,s:e])                       # R_i, G_i constant
                AI=A[s:e,s:e].T; CI=C[s:e,s:e].T
                for L in (AI,CI): assert within(matmul(R,L,p),R) and within(matmul(G,L,p),G)
                A1=matmul(R,AI,p); A2=matmul(A1,AI,p)
                L=(matmul(A1,CI,p)-matmul(matmul(R,CI,p),AI,p)-A2)%p
                rg=rank(G,p); assert rank(R,p)-rg==d
                if step==2:
                    assert within(L,G)
                    if diag:
                        assert within(A2,G)                                              # A^2 = 0 on T
                        V=tail(E[j+2],S['pE'][j+2],e)[:,n:]; P=Ej[:,n:]
                        for _ in range(2):
                            Q=np.zeros_like(P); Q[:,1:]=P[:,:-1]*np.array(S['inv'][1:K+1])%p; P=Q
                        assert within(P,V)                                               # J^2 A_s(j) in A_s'(j+2)
                else:
                    assert (rank(np.vstack([G,L]),p)-rg if L.size else 0)<=y             # rank of CA-AC-A^2 on T
                    assert d-((rank(np.vstack([G,A1]),p)-rg) if A1.size else 0)<=f       # corank of A on T
            if step==1: assert sumy<=2*(g+1) and sumf<=(a+1)*(g+1)
            else: assert sumf<=(a+2)**2-1+(g-a)*(a+2)
            if diag: assert j+1<=(g*g+3*g+1 if step==2 else 6*(g+1)**2+g)
            out.append((step,j,g,stats))
    return out
def rows_system(A,C,b,p):
    A=np.asarray(A); n=len(b); return A.T[::-1,::-1]%p,(np.eye(n,dtype=np.int64)-np.asarray(C))[::-1,::-1]%p,np.asarray(b)[::-1]%p
def summary(name,S,res):
    d=[len(x) for x in S['pF']]; mx=max((t for r in res if r[0]==2 for t in r[3]),default=(0,0))
    tight=sum(1 for r in res if r[0]==2 for t in r[3] if t[0]==t[1]>0)
    print(f"{name}: n={S['n']} well defined to degree {S['kmax']}{'+' if S['kmax']==S['K'] else ''}; dim F={d}; largest block (|D|,f)={mx}; blocks with |D|=f>0: {tight}",flush=True)
