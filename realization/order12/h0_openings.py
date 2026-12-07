"""Explicit openings (stages 1..8) of the one type that PROOF_H0.md, Section 3 leaves (type B), exact modulo a prime P = 1 mod 4. Command: python3 h0_openings.py
Each opening is built from the ladder of rows, converted to a strictly triangular A and a diagonal C, and then tested from the definitions only:
F_k = span of w eta - (coefficient of t^k) C^k eta, |w| <= k. Expected ranks on stages 2..8 for k=2..6: 1,2,4,5,6;
the row V orthogonal to F_6 must satisfy V f(C) eta = const f(x), x = c_7 = c_8. These are openings, not methods; they show that type B is not excluded by the first eight stages.
Type A3: the same construction gives c_6 = c_7 = c_8 for both roots of 2 rho^2 - 6 rho + 5, which contradicts u(C-x) = -w at stage 6 (PROOF_H0.md, Section 3, type A3)."""
import random, sympy as sp
P=sp.nextprime(10**9)
while P%4!=1: P=sp.nextprime(P)
inv=lambda a:pow(a%P,-1,P); fr=lambda a,b:a*inv(b)%P
def rref(M):
    M=[[z%P for z in r] for r in M]; piv=[]; r=0
    for c in range(len(M[0])):
        i=next((i for i in range(r,len(M)) if M[i][c]),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; iv=inv(M[r][c]); M[r]=[z*iv%P for z in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[(z-f*w)%P for z,w in zip(M[i],M[r])]
        piv.append(c); r+=1
    return M[:r],piv
def null(M):
    n=len(M[0]); R,pv=rref(M); out=[]
    for f in [c for c in range(n) if c not in pv]:
        v=[0]*n; v[f]=1
        for r,p in zip(R,pv): v[p]=-r[f]%P
        out.append(v)
    return out
def solve(cols,rhs):
    """unique solution of sum s_i cols[i] = rhs; asserts consistency"""
    M=[[c[i] for c in cols]+[rhs[i]] for i in range(len(rhs))]; R,pv=rref(M)
    assert pv==list(range(len(cols))),'inconsistent or not unique'; return [r[-1] for r in R]
def mul(X,Y): return [[sum(a*b for a,b in zip(r,c))%P for c in zip(*Y)] for r in X]
def test(MA,MC,m1,ranks,name):
    n=7; nodes=[MC[i][i] for i in range(n)]
    S=[]                                        # eigenrows adapted to the flag
    for i in range(n):
        s=[0]*n; s[i]=1
        for j in range(i-1,-1,-1):
            num=sum(s[l]*MC[l][j] for l in range(j+1,i+1))%P; d=(nodes[i]-nodes[j])%P
            if d: s[j]=num*inv(d)%P
            else: assert num==0,'C not diagonalizable'
        S.append(s)
    R,_=rref([s+[int(i==j) for j in range(n)] for i,s in enumerate(S)]); Si=[r[n:] for r in R]
    A=mul(mul(S,MA),Si); C=mul(mul(S,MC),Si)
    assert all(C[i][j]==(nodes[i] if i==j else 0) for i in range(n) for j in range(n)) and all(A[i][j]==0 for i in range(n) for j in range(i,n))
    z=[sum(s*m for s,m in zip(r,m1))%P for r in S]        # C eta on stages 2..8
    lev=[(z,1)]; pw=z; D=[]; got=[]
    for k in range(2,7):
        lev=[q for v,p in lev for q in (([sum(a*b for a,b in zip(r,v))%P for r in A],p*inv(k)%P),([c*a%P for c,a in zip(nodes,v)],p))]
        pw=[c*a%P for c,a in zip(nodes,pw)]
        D=rref(D+[[(a-p*b)%P for a,b in zip(v,pw)] for v,p in lev])[0]; got.append(len(D))
        if k==4: assert len(rref([r[:4] for r in D])[0])==min(len(D),4)
        if k==5: assert len(rref([r[:5] for r in D])[0])==5      # F_5 is isomorphic to its values at stages 2..6
        if k==6: assert len(rref([r[:6] for r in D])[0])==6
    assert got==ranks,(name,got)
    V,=null(D); x=nodes[6]; assert nodes[5]==x and V[6]
    mom=[sum(v*pow(c,k-1,P)*a for v,c,a in zip(V,nodes,z))%P for k in range(1,7)]
    assert mom[0] and all(mom[i+1]==x*mom[i]%P for i in range(5))
    print(name,'ranks of F_2..F_6 on stages 2..8:',got,'; V f(C)eta = const f(x), x=c_7=c_8: True')
rnd=lambda:random.randrange(2,P); random.seed(1)
I_=pow(next(g for g in range(2,99) if pow(g,(P-1)//2,P)==P-1),(P-1)//4,P)
Z=lambda:[[0]*7 for _ in range(7)]
def typeA(sign):
    x=(3+sign*I_)*inv(2)%P; assert (2*x*x-6*x+5)%P==0
    MA,MC=Z(),Z(); c2,c3=rnd(),rnd()            # rows: e2,u2,u3,u4,u5,u,V ; c=1
    MC[0][0]=c2; MC[1][1]=c3; MA[1][0]=fr(1,24); MC[1][0]=(fr(1,12)-c3*fr(1,6))%P
    MA[2][1]=1; MC[2][2]=1; MC[2][1]=P-1; MA[3][2]=1; MC[3][3]=1
    u3=[fr(1,k+1) for k in (1,2,3)]; u4=[1]*3; w=[pow(x,k+2,P)*fr(1,(k+1)*(k+2))%P for k in (1,2,3,4)]
    MA[4][2],MA[4][3]=solve([u3,u4],[w[k]*fr(1,k+1)%P for k in (1,2,3)])
    MC[4][4],MC[4][2],MC[4][3]=solve([w[:3],u3,u4],w[1:])
    assert MC[4][4]==x; print('type A3: c_6 = x = c_7 = c_8, root',sign)
def typeB():
    MA,MC=Z(),Z(); c2,c3,c5,c6,la=(rnd() for _ in range(5))       # rows: e2,u2,u3,y,w,u,V ; x=1
    w=[fr(1,(k+1)*(k+2)) for k in (1,2,3,4)]; y=[w[k]*fr(1,k+1)%P for k in (1,2,3)]      # y = wA
    q=[(w[k]-c6*w[k-1])%P for k in (1,2,3)]; u3=[(a-la*b)%P for a,b in zip(q,y)]         # q = w(C-c6) = u3 + la y
    u2=[u3[1]*fr(1,2)%P,u3[2]*fr(1,3)%P]                                                  # u2 = u3 A
    c4,be=solve([u3[:2],u2],u3[1:])
    MC[0][0]=c2; MC[1][1]=c3; MA[1][0]=u2[1]*fr(1,2)%P; MC[1][0]=(u2[1]-c3*u2[0])%P
    MA[2][1]=1; MC[2][2]=c4; MC[2][1]=be
    MA[3][1],MA[3][2]=solve([u2,u3[:2]],[y[1]*fr(1,2)%P,y[2]*fr(1,3)%P])
    MC[3][3]=c5; MC[3][1],MC[3][2]=solve([u2,u3[:2]],[(y[1]-c5*y[0])%P,(y[2]-c5*y[1])%P])
    MA[4][3]=1; MC[4][4]=c6; MC[4][2]=1; MC[4][3]=la
    MA[5][4]=1; MC[5][5]=1; MC[5][4]=P-1; MA[6][5]=1; MC[6][6]=1
    test(MA,MC,[1,u2[0],u3[0],y[0],w[0],fr(1,2),1],[1,2,4,5,6],'type B')
typeA(1); typeA(-1)
for _ in range(3): typeB()
