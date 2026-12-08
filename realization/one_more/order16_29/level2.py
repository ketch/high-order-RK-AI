"""level2.py P COUNT SEED: ends of type B over the states Ia, Ib, IIa, IIb modulo P (see NOTES.md, Section 4).
Functionals on V_k = t P_(k-1) are lists of their values on t, ..., t^k. Random state (a,b); all nodes (x,w) of a coupled first block;
then the matrices La, Pi of the second block and the number kappa that has to be -1."""
import sys, random
P,CNT,SEED=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); random.seed(SEED)
inv=lambda x:pow(x,-1,P)
def rref(M):
    M=[[x%P for x in r] for r in M]; piv=[]; r=0
    for c in range(len(M[0])):
        i=next((i for i in range(r,len(M)) if M[i][c]),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; k=inv(M[r][c]); M[r]=[x*k%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: k=M[i][c]; M[i]=[(x-k*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return M[:r],piv
rank=lambda M:len(rref(M)[1])
def null(M,n):
    R,piv=rref(M); out=[]
    for f in range(n):
        if f in piv: continue
        v=[0]*n; v[f]=1
        for r,c in zip(R,piv): v[c]=-r[f]%P
        out.append(v)
    return out
def solve(cols,rhs):      # sum x_i cols_i = rhs, or None; also says whether the solution is unique
    n=len(cols); M=[[c[j] for c in cols]+[rhs[j]] for j in range(len(rhs))]; R,piv=rref(M)
    if n in piv: return None,False
    x=[0]*n
    for r,c in zip(R,piv): x[c]=r[n]
    return x,len(piv)==n
J=lambda f:[0]+[x*inv(i+2)%P for i,x in enumerate(f)]        # f = coefficients of t, t^2, ...
T=lambda f:[0]+list(f)
pad=lambda f,n:(list(f)+[0]*n)[:n]
lin=lambda a,f,b,g:[(a*x+b*y)%P for x,y in zip(f,g)]
ap=lambda F,f:sum(x*y for x,y in zip(F,f))%P
val=lambda x:[pow(x,j,P) for j in range(1,7)]
der=lambda x:[j*pow(x,j-1,P)%P for j in range(1,7)]
d2=lambda x:[j*(j-1)*pow(x,j-2,P)%P if j>1 else 0 for j in range(1,7)]
def state(nm):            # functional N of stage 9 on V_6, unit c_4 = 1
    a,b=random.randrange(2,P),random.randrange(2,P); k=a
    if nm=='Ia': return (a,b),[(x+(2*a if j==1 else 0)+(b if j==0 else 0))%P for j,x in enumerate(d2(1))]   # f''(1)+a f''(0)+b f'(0)
    q=[0,1,-2,1] if nm[:2]=='Ib' else None
    if nm=='Ib':          # y=a, N_7=f'(1)+b f'(0)
        y=a; N=[(u-v*inv(1-y))%P for u,v in zip(der(1),val(1))]; N[0]=(N[0]-b*(1-y)*inv(y))%P
        J2=J(J(q)); A=-ap(N,J2)*inv(ap(val(y),J2)); return (a,b),[(u+A*v)%P for u,v in zip(N,val(y))]
    aa=k**3*(6*k*k-15*k+10)%P
    if nm=='IIa': N=[(u-aa*v)%P for u,v in zip(der(k),der(1))]; N[0]=(N[0]+b)%P; return (a,b),N
    y=b; g=[-k*inv(2)]; 
    def mulx(f,r): return [(u-r*v)%P for u,v in zip(T(f),list(f)+[0])]
    q=mulx(mulx(mulx([1],1),inv(2)),k); J2=J(J(q))
    M=[(u*inv(k-y)-aa*v*inv(1-y))%P for u,v in zip(val(k),val(1))]; B=-ap(val(y),J2)*inv(ap(M,J2)); return (a,b),[(u+B*v)%P for u,v in zip(val(y),M)]
shift=lambda F:F[1:]; FJ=lambda F:[F[j+1]*inv(j+2)%P for j in range(len(F)-1)]
def relation(X,n):        # X: two polynomials in V_n; relation t x_t + J x_J + x_0 = 0 (unique if dim = 5)
    rows=[pad(T(X[0]),n+1),pad(T(X[1]),n+1),J(X[0]),J(X[1]),pad(X[0],n+1),pad(X[1],n+1)]
    K=null([list(c) for c in zip(*rows)],6)
    if len(K)!=1: return None
    k=K[0]; return [lin(k[2*i],X[0],k[2*i+1],X[1]) for i in range(3)]
def sqrt(a):
    a%=P
    return next((x for x in range(P) if x*x%P==a),None)
if __name__=='__main__':
    for nm in ('Ia','Ib','IIa','IIb'):
        seen=0; tries=0; tab=[]; nodes0=0; bad=0
        while seen<CNT and tries<40*CNT:
            tries+=1
            try: par,N=state(nm)
            except ValueError: continue
            L=[N[:5],shift(N),FJ(N)]
            if rank(L)<3: continue
            V=null(L,5); R=relation(V,5)
            if R is None: continue
            vt,vJ,v0=R
            for x in range(P):
                u1=J(lin(x,vt,1,v0))
                if not any(u1): continue
                for w in range(P):
                    if w==x: continue
                    h=lin(w,vt,1,v0); u2=[(p-x*q)%P for p,q in zip(T(h),list(h)+[0])]
                    rows=[u1+[0],u2+[0],J(u1),J(u2),T(u1),T(u2)]
                    if rank([u1,u2])<2 or rank(rows)>5: continue
                    M=null(rows,7)                     # M_7(12)
                    if len(M)!=2: bad+=1; continue
                    # (j+1) m_a(t^j) = sum La_ab nu_b(t^j) + sum Pi_ab m_b(t^j), nu_b(t^j) = j m_b(t^(j-1)), j = 2..7
                    nu=[[j*m[j-2]%P for j in range(2,8)] for m in M]; mm=[m[1:] for m in M]
                    S=[solve(nu+mm,[(j+1)*m[j-1]%P for j in range(2,8)]) for m in M]
                    if any(s[0] is None for s in S): tab.append((par,x,w,'no solution')); seen+=1; continue
                    if not all(s[1] for s in S): tab.append((par,x,w,'not unique')); seen+=1; continue
                    La=[s[0][:2] for s in S]; Pi=[s[0][2:] for s in S]; tr=(La[0][0]+La[1][1])%P; de=(La[0][0]*La[1][1]-La[0][1]*La[1][0])%P
                    r=sqrt(tr*tr-4*de); seen+=1; trP=(Pi[0][0]+Pi[1][1])%P
                    if r is None or r==0: tab.append((par,x,w,'eigenvalues not rational, tr Pi %d'%trP)); continue
                    ev=[(tr+r)*inv(2)%P,(tr-r)*inv(2)%P]; E=[null([[ (La[0][0]-e),La[1][0]],[La[0][1],(La[1][1]-e)]],2)[0] for e in ev]
                    kap=[]
                    for e in E:
                        eP=[(e[0]*Pi[0][c]+e[1]*Pi[1][c])%P for c in (0,1)]; s,_=solve(E,eP); kap.append(s[E.index(e)])
                    tab.append((par,x,w,'nodes',ev,'kappa',kap,'tr Pi',trP))
        print(nm,'states tried',tries,'coupled blocks',len(tab),'other dimensions',bad)
        from collections import Counter
        many={x for x,c in Counter((t[0],t[1]) for t in tab).items() if c>P//2}
        good=[t for t in tab if (t[0],t[1]) not in many and t[1] and t[2]]
        for t in good: print('   (a,b)',t[0],'x',t[1],'w',t[2],*t[3:],'| control (nodes {x,w}, kappa = 1 at x):',t[3]=='nodes' and set(t[4])=={t[1],t[2]} and t[6][t[4].index(t[1])]==1)
