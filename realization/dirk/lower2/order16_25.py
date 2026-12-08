"""order16_25.py FILE...: the stored 25-stage DIRK methods of order 16 for linear problems against Proposition 8 of NOTES.md. [N]
Checks: all 2^16-1 conditions b w(A,C) 1 = <w(J,t)1>, |w| <= 15; dimensions at both ends; a_nn = 0, c_n = 1; every row on the stages 2..24 orthogonal to F_8 kills P_8,
where P_8 = tQ, deg Q = 7, <t(1-t)Q t^a> = 0 for a <= 6, at both ends.  Control: the same rows do not kill the corresponding polynomial of degree 7."""
import sys, os; import dims as D; from mpmath import mp, mpf, matrix, lu_solve
def special(m):      # tQ, deg Q = m-1 monic, <t(1-t) Q t^a> = 0, a <= m-2; coefficients of t^1..t^m
    f=lambda i: mpf(1)/((i+2)*(i+3)); N=m-1
    M=matrix(N,N); r=matrix(N,1)
    for a in range(N):
        for i in range(N): M[a,i]=f(a+i)
        r[a]=-f(a+N)
    x=lu_solve(M,r); return [x[i] for i in range(N)]+[mpf(1)]
for fn in sys.argv[1:]:
    A,b,n=D.load(fn); c=[mp.fsum(A[i]) for i in range(n)]
    # conditions: rows b w, level by level, with the polynomial weights kept as functionals: <w(J,t)1> computed by the transposed operators on weights
    mx=mpf(0); cnt=0; mp.dps=60
    An=[[+x for x in r] for r in A]; cn=[+x for x in c]
    lev=[([+x for x in b],[mpf(1)])]           # (row, weight polynomial omega): row.1 = <omega>
    for L in range(0,16):
        nx=[]
        for r,w in lev:
            mx=max(mx,abs(mp.fsum(r)-mp.fsum(x/(i+1) for i,x in enumerate(w)))); cnt+=1
            if L<15 and L<9:
                rA=[mp.fsum(r[i]*An[i][j] for i in range(j,n)) for j in range(n)]; W=[x/(i+1) for i,x in enumerate(w)]
                nx+= [(rA,[mp.fsum(W)]+[-x for x in W]),([x*y for x,y in zip(r,cn)],[mpf(0)]+w)]
        if L==8: # remaining lengths: all pairs (row word of length 8) x (column word of length <= 7)
            rows8=lev; break
        lev=nx
    cols=[([mpf(1)]*n,[mpf(1)])]; allc=list(cols)
    for L in range(7):
        nx=[]
        for v,w in cols: nx+=[([mp.fsum(An[i][j]*v[j] for j in range(i+1)) for i in range(n)],[mpf(0)]+[x/(i+1) for i,x in enumerate(w)]),([x*y for x,y in zip(cn,v)],[mpf(0)]+w)]
        allc+=nx; cols=nx
    for r,w in rows8:
        for v,u in allc[1:]:
            mx=max(mx,abs(mp.fdot(r,v)-mp.fsum(x*y/(i+j+1) for i,x in enumerate(w) if x for j,y in enumerate(u) if y))); cnt+=1
    print(os.path.basename(fn),n,'stages;',cnt,'conditions, largest error',mp.nstr(mx,3)); mp.dps=130
    for side,(A1,c1,e1) in {'left':(A,c,[mpf(1)]*n),'right':([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-c[n-1-i] for i in range(n)],[b[n-1-i] for i in range(n)])}.items():
        d,piv,bas=D.spaces(A1,c1,e1,8); R=D.rows(bas[8],n)
        val={m:max(abs(mp.fdot((r[q],e1[q]*mp.polyval(special(m)[::-1]+[0],c1[q])) for q in range(1,n)))/max(abs(x) for x in r) for i,r in R.items() if i<n-1) for m in (7,8)}
        print('  %-5s dims F_1..F_8 %s  a_nn, 1-c_n: %s %s  rows of R_8(24): %d, max |r(P_8)| %s, control max |r(P_7)| %s'%(side,d,mp.nstr(A1[n-1][n-1],3),mp.nstr(1-c1[n-1],3),len([i for i in R if i<n-1]),mp.nstr(val[8],3),mp.nstr(val[7],3)))
