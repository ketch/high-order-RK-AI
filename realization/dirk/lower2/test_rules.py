"""test_rules.py KMAX FILE...        stored methods [N]      (both ends, 130 digits)
   test_rules.py mod DUMPFILE...    openings of open.cpp [M] (type O; NT=1 in the environment: type N)
Tests the statements of Section 2 of NOTES.md on actual tableaux.  For every stage m: its order, whether a_mm = 0, and for every l <= order whether the rank
of the action of V_l(m) on T_l grows at m.  Checked: monotonicity, kappa >= 0, (c), explicit stages (Lemma 3), Lemma 4 (blocks), Lemma 5.
Counters in parentheses: how often the hypothesis held with equality or the weaker statement for explicit methods (Lemma 5 with 2 instead of 3) failed."""
import sys, os
from collections import Counter
NT=int(os.environ.get('NT','0')); C=Counter()
def check(data,kmax,M,name):
    """data: list over the relevant stages of (order, a_is_zero, {l: new?}); orders >= kmax are stored as kmax"""
    rank={l:0 for l in range(1,kmax+1)}; rho=dict(rank); blk=dict(rank); ocount=Counter(); err=[]; L0=3 if not NT else 2
    for m,(o,ex,new) in enumerate(data):
        Kb={l:rank[l]==rho[l] for l in rank}; k0={l:rank[l]-rank.get(l+1,0) for l in rank}; r0=dict(rank)
        if any(ocount[l]==0 and rho[l]==0 for l in range(L0,o)): err.append(('first',m))
        ocount[o]+=1
        for l in range(1,o+1): rho[l]+=1; rank[l]+=new[l]
        Ka={l:rank[l]==rho[l] for l in rank}
        for l in range(L0,o):
            C['monotone']+=1
            if new[l] and not new[l+1]: err.append(('monotone',m,l))
            if Kb[l] and not Ka[l] and not new[l+1]: err.append(('(c)',m,l))
            if o>=l+2 and Ka[l]:
                C['explicit']+=1
                if not ex: err.append(('explicit',m,l))
            if l+2<=kmax and Ka[l] and ocount[l+1]==1:
                C['Lemma 5']+=1; C['Lemma 5: %d rows'%rho[l+1]]+=1
                if rho[l+1]>3: err.append(('Lemma 5',m,l))
        for l in range(L0,kmax-1):
            if rank[l]<M(l) and rank[l]<rank[l+1]: err.append(('kappa',m,l))
            if l>o: continue
            if o in (l,l+1) or (new[l+1] and not new[l]): blk[l]=0
            elif new[l]:
                blk[l]+=1; lim=2*k0[l]+(0 if Ka[l] else 1); C['block of %d new stages, kappa = %d'%(blk[l],k0[l])]+=1
                if blk[l]>lim: err.append(('block',m,l,blk[l],k0[l]))
    if err: print(name,'VIOLATED',err[:5])
    return not err
if __name__=='__main__':
    ok=0; tot=0
    if sys.argv[1]!='mod':
        import dims as D; from mpmath import mp, mpf
        kmax=int(sys.argv[1])
        def run(A,c,eta,name):
            n=len(c); d,piv,bas=D.spaces(A,c,eta,kmax); info={}
            for l in range(1,kmax+1):
                R=D.rows(bas[l],n); bad,rk=D.rankgrow([(i,[mp.fdot((r[q],eta[q]*c[q]**j) for q in range(n) if r[q]!=0) for j in range(1,l+1)]) for i,r in sorted(R.items())]); info[l]=set(bad)
            data=[]
            for i in range(1,n):
                o=max([l for l in range(1,kmax+1) if i not in piv[l]]); data.append((o,abs(A[i][i])<mpf(10)**-60,{l:int(i not in info[l]) for l in range(1,o+1)}))
            return check(data,kmax,lambda l:l,name)
        for fn in sys.argv[2:]:
            A,b,n=D.load(fn); c=[mp.fsum(A[i]) for i in range(n)]; nm=os.path.basename(fn)
            tot+=2; ok+=run(A,c,[mpf(1)]*n,nm+' left'); ok+=run([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-c[n-1-i] for i in range(n)],[b[n-1-i] for i in range(n)],nm+' right')
    else:
        for fn in sys.argv[2:]:
            L=open(fn).read().split('\n'); p=0
            while p<len(L) and L[p].strip():
                P,n=map(int,L[p].split()); A=[list(map(int,L[p+1+i].split())) for i in range(n)]; c=list(map(int,L[p+1+n].split())); p+=n+2
                eta=[1]*n
                if NT: eta[0]=0
                inv=lambda a:pow(a,P-2,P); B={}; new=[]; kmax=int(os.environ.get('KMAX','9')); bases={}
                def add(v):
                    v=v[:]
                    for i in range(n):
                        if v[i]:
                            if i in B: k=v[i]; v=[(x-k*y)%P for x,y in zip(v,B[i])]
                            else: k=inv(v[i]); B[i]=[x*k%P for x in v]; return B[i]
                mulA=lambda v:[sum(A[i][j]*v[j] for j in range(i+1))%P for i in range(n)]
                for k in range(1,kmax+1):
                    x=[eta[i]*pow(c[i],k-1,P)%P for i in range(n)]; cand=[[(y-ci*xi*inv(k))%P for y,ci,xi in zip(mulA(x),c,x)]]
                    for v in new: cand+=[mulA(v),[ci*z%P for ci,z in zip(c,v)]]
                    new=[w for w in map(add,cand) if w]; bases[k]=dict(B)
                newl={}
                for k in range(1,kmax+1):
                    E={}; S=set()
                    for i in range(1,n):
                        if i in bases[k]: continue
                        r=[0]*n; r[i]=1
                        for j in sorted([z for z in bases[k] if z<i],reverse=True): r[j]=-sum(r[l]*bases[k][j][l] for l in range(j+1,i+1))%P
                        w=[sum(r[l]*pow(c[l],j,P) for l in range(1,n))%P for j in range(0 if NT else 1,k+1)]
                        for q in range(len(w)):
                            if w[q]:
                                if q in E: f=w[q]; w=[(x-f*y)%P for x,y in zip(w,E[q])]
                                else: f=inv(w[q]); E[q]=[x*f%P for x in w]; S.add(i); break
                    newl[k]=S
                data=[]
                for i in range(1,n):
                    o=max(k for k in range(1,kmax+1) if i not in bases[k]); data.append((o,A[i][i]==0,{l:int(i in newl[l]) for l in range(1,o+1)}))
                tot+=1; ok+=check(data,kmax,lambda l:l+NT,fn)
    print('ends tested %d, all statements hold at %d'%(tot,ok)); print('counters:',dict(sorted(C.items())))
