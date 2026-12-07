"""(1) Endpoint polynomials: for L_q = shifted Legendre, <t L_q' r> = r(1), <-(1-t) L_q' r> = r(0) for deg r <= q-1 (exact, q=2..8).
(2) The order-10 analogue on the 14-stage tableaux over F_P (realization/checks/order10_short): e_14 in E_5 with polynomial t L_5',
    e_1 in Eh_5 with weight of the form K (1-t) L_5', and the pairing Fh_5/Fh_4 x F_5/F_4 is nondegenerate."""
import sympy as sp, glob
t=sp.symbols('t')
for q in range(2,9):
    L=sp.expand(sp.legendre(q,2*t-1)); dL=sp.diff(L,t)
    for k in range(q):
        assert sp.integrate(sp.expand(t*dL*t**k),(t,0,1))==1
        assert sp.integrate(sp.expand(-(1-t)*dL*t**k),(t,0,1))==(-1)**(q)*(1 if k==0 else 0)
print('endpoint formulas: q=2..8 exact; sign at 0 is (-1)^q')
def rref(M,P):
    M=[r[:] for r in M]; piv=[]; r=0; n=len(M[0]) if M else 0
    for c in range(n):
        i=next((i for i in range(r,len(M)) if M[i][c]%P),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; iv=pow(M[r][c],-1,P); M[r]=[x*iv%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[(x-f*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
    return M[:r],piv
def load(fn):
    P=int(fn.split('_F')[1].split('_')[0]); d={}; 
    for l in open(fn):
        w=l.split()
        if not w or w[0]=='#': continue
        d[(w[0],)+tuple(map(int,w[1:-1]))]=int(w[-1])
    s=max(k[1] for k in d); g=lambda *k:d.get(k,0)%P
    A=[[g('a',i,j) for j in range(1,s+1)] for i in range(1,s+1)]
    return P,s,A,[g('c',i) for i in range(1,s+1)],[g('eta',i) for i in range(1,s+1)],[g('b',i) for i in range(1,s+1)]
def spaces(A,D,z,K,P):
    n=len(z);deg=K+1;inv=[0]+[pow(i,-1,P) for i in range(1,deg+2)]
    S=[[1]+[0]*deg+z]; out=[]
    for k in range(K+1):
        if k:
            new=[]
            for r in S:
                p,x=r[:deg+1],r[deg+1:]
                new.append([0]+[p[i]*inv[i+1]%P for i in range(deg)]+[sum(a*b for a,b in zip(R,x))%P for R in A])
                new.append([0]+p[:deg]+[d*y%P for d,y in zip(D,x)])
            S=S+new
        S,piv=rref(S,P)
        out.append((S,[r[deg+1:] for r,pv in zip(S,piv) if pv>deg]))
    return out,deg
for fn in sorted(glob.glob('../checks/order10_short/tableau_F*.txt')):
    P,s,A,c,eta,b=load(fn)
    if not P>30: continue
    L,deg=spaces(A,c,eta,5,P)
    At=[[A[s-1-j][s-1-i] for j in range(s)] for i in range(s)]
    R,_=spaces(At,[(1-x)%P for x in c[::-1]],b[::-1],5,P)
    F=[len(x[1]) for x in L];Fh=[len(x[1]) for x in R]
    def poly(S,target):   # polynomial of a column in S_5
        piv=[r[deg+1:]+r[:deg+1] for r in S]; M,pv=rref(piv,P); v=target+[0]*(deg+1)
        for r,pc in zip(M,pv):
            f=v[pc]; v=[(x-f*y)%P for x,y in zip(v,r)]
        return None if any(v[:s]) else [(-x)%P for x in v[s:]]
    e=[0]*(s-1)+[pow(b[-1],-1,P)]; Pe=poly(L[5][0],e)
    want=sp.Poly(sp.expand(t*sp.diff(sp.legendre(5,2*t-1),t)),t).all_coeffs()[::-1]; want=[int(x)%P for x in want]+[0]*(deg+1-len(want))
    l=[0]*(s-1)+[pow(eta[0],-1,P)]; Pl=poly(R[5][0],l)
    G=[[sum(x*y for x,y in zip(f,g[::-1]))%P for g in R[5][1]] for f in L[5][1]]
    print(fn.split('/')[-1],'F',F,'Fh',Fh,'e_s poly = tL5\':',Pe==want,' reflected:',Pl==want,' rank of pairing Fh_5 x F_5:',len(rref(G,P)[0]))
