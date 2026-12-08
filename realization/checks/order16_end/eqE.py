"""eqE.py P   Equation (E) at the level of functionals, by complete enumeration modulo P (own code).
Functional on V_k: list of values on t..t^k. Opening I: N_7 = f'(1)+d f'(0), U_4(7) = <t^2(t-1)^2>; opening II: N_7 = f(k)-a f(1), U_4(7) = <t(t-1)(t-1/2)(t-k)>.
For ALL d or k, c_8, N_8 (modulo N_7), c_9: N_8 kills Jq, (t-c_8)q; N_9 kills JV', (t-c_9)V', V' = kernel of N_7, N_8 in V_5.
(E): (i+1-n1) N_9(t^i) = la i N_9(t^(i-1)), i = 2..6, linear in (n1, la). All solutions are listed by state.
Functionals that cannot come from rows are excluded first (and counted): rho A = 0; N_7, N_8, N_9 dependent on V_5 for alpha, beta;
c_8 = c_9 with a component of N_8 in N_9(t-c_9). Prediction for alpha and beta (CHECK.md, Lemma 3): always la = c_9, and never n1 = 0."""
import sys
from collections import Counter
P=int(sys.argv[1]); inv=[0]+[pow(i,-1,P) for i in range(1,P)]
def rref(M,n):
    M=[r[:] for r in M]; piv=[]; r=0
    for c in range(n):
        i=next((i for i in range(r,len(M)) if M[i][c]),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; k=inv[M[r][c]]; M[r]=[x*k%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: k=M[i][c]; M[i]=[(x-k*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return M[:r],piv
def null(M,n):
    R,piv=rref(M,n); out=[]
    for f in range(n):
        if f in piv: continue
        v=[0]*n; v[f]=1
        for r,c in zip(R,piv): v[c]=-r[f]%P
        out.append(v)
    return out
J=lambda f:[0]+[x*inv[i+2]%P for i,x in enumerate(f)]
mt=lambda f,y:[(a-y*b)%P for a,b in zip([0]+f,f+[0])]
ap=lambda N,f:sum(a*b for a,b in zip(N,f))%P
cnt=Counter(); states=Counter(); h=inv[2]
def run(op,par,N7,q):
    assert ap(N7,q+[0])==0
    for c8 in range(P):
        S=null([J(q),mt(q,c8)],5); S=[s for s in S]; R,_=rref([N7]+S,5)
        # complement of N7 in the space S
        B=[]
        for s in S:
            if len(rref([N7]+B+[s],5)[1])==2+len(B): B.append(s)
        assert len(B)==2 and len(S)==3
        for N8 in [B[1]]+[[(x+u*y)%P for x,y in zip(B[0],B[1])] for u in range(P)]:
            V=null([N7,N8],5); g=ap(N8,q+[0])!=0
            JV=[J(v) for v in V]
            for c9 in range(P):
                for N in [null(JV+[mt(v,c9) for v in V],6)]:
                    if not N: continue
                    if len(N)>1: states[op,'N_9 not unique','alpha/beta' if g else 'gamma']+=1; Ns=N+[[(a+b)%P for a,b in zip(N[0],N[1])]]
                    else: Ns=N
                    for N9 in Ns:
                        l=[N9[i]*inv[i+1]%P for i in range(1,6)]; al=len(rref([N7,l],5)[1])==1
                        st=op+(' gamma' if not g else ' alpha' if al else ' beta'); states[st]+=1
                        if not any(l): cnt['excluded: '+st,'rho A = 0']+=1; continue
                        if g and len(rref([N7,N8,N9[:5]],5)[1])<3: cnt['excluded: '+st,'N_7, N_8, N_9 dependent on V_5 (rows not faithful)']+=1; continue
                        if c8==c9 and len(rref([N7,[(N9[i+1]-c9*N9[i])%P for i in range(5)]],5)[1])>1: cnt['excluded: '+st,'c_8 = c_9, N_9(t-c_9) not a multiple of N_7 (C not diagonal)']+=1; continue
                        states['admitted '+st]+=1
                        if g and not al and c8!=c9: states['WRONG']+=1
                        for X in [rref([[N9[i-1],i*N9[i-2]%P,(i+1)*N9[i-1]%P] for i in range(2,7)],3)]:
                            R2,pv=X
                            if 2 in pv: continue
                            if len(pv)<2: cnt[st,'more than one solution (n1,la)']+=1; continue
                            n1,la=R2[0][2],R2[1][2]
                            s='n1 = 0' if n1==0 else 'n1 = 1' if n1==1 else 'n1 = 2' if n1==2 else 'n1 other'
                            s+=', la = c_9' if la==c9 else ', la != c_9'
                            if op=='II':
                                k=par; s+=', 6k^2-15k+10 = 0' if (6*k*k-15*k+10)%P==0 else ''; s+=', 18k^3-39k^2+25k-3 = 0' if (18*k**3-39*k*k+25*k-3)%P==0 else ''
                            cnt[st,s]+=1
for d in range(1,P): run('I',d,[(j+(d if j==1 else 0))%P for j in range(1,6)],[0,1,P-2,1])
for k in range(2,P):
    a=k**3*(6*k*k-15*k+10); q=[1]
    for r in (1,h,k): q=mt(q,r)
    run('II',k,[(k**j-a)%P for j in range(1,6)],q)
print('P =',P); print(' functionals N_9 per state:'); [print('  %6d'%v,k) for k,v in sorted(states.items(),key=str)]; print(' solutions of (E) for functionals:')
for k,v in sorted(cnt.items()): print('  %6d'%v,*k,sep='  ')
