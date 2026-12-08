"""Certificate for the F2 order-fourteen seed used by the dense predictor."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
root=here.parents[1]
lib=root/'realization/checks/order14_nonlinear'
sys.path.insert(0,str(lib))
import halves as H
from halves import *
from types import SimpleNamespace
src=root/'realization/moderate/explicit7/data/s25_p14_minerr.txt'
lines=src.read_text().splitlines()
def numbers(line): return [Q(Fr(s)) for s in line.split(' = ')[-1].split()]
Y=numbers(lines[2]); hidden=numbers(lines[3])
ref=[[z]*25 for i in range(25)]
for line in lines:
    l=line.split()
    if l[0]=='a': ref[int(l[1])-1][int(l[2])-1]=Q(Fr(l[3]))
def polrows(m):
    b=(12*m*m*m-6*m*m-54*m+36)/(11*m*m-25*m+12); a=m*b
    v=[z,one,-b,2*a/3+b,-5*a/6-b/3,3*a/10]; om=J(v)
    h=[z,z,z,Q(Fr(1,3)),Q(Fr(-1,2)),Q(Fr(1,5))]
    sv=[z]+v; L=[h,v,sv,om]
    cf=solve([[f[k] if k<len(f) else z for f in L] for k in (1,2,3,4)],[[h[k-1]] for k in (1,2,3,4)])
    g=cf[0][0]; D=-ap(der(one,1),v); Z=-ap(der(one,2),v)-2*D*v[2]
    n9=comb((one,der(one,2)),(D,der0(2)),(Z,der0(1)))
    def func(kill,other,n):
        M=[[p[i] if i<len(p) else z for i in range(1,n+1)] for p in kill]+other
        return [z]+[q[0] for q in solve(M,[[z]]*(n-1)+[[one]])]+[z]*(7-n)
    n10=func([om,J(h),sh(v,g),sh(h,g)],[[n9[i]*Fr(1,i*i) for i in range(1,7)],[Q(Fr(1+(i-1)%2,i)) for i in range(1,7)]],6)
    n11=func([v,sv,[z]+sv,om,[z]+om,J(om)],[[Q(Fr(1+(i-1)%3,i)) for i in range(1,8)]],7)
    return SimpleNamespace(**locals())
def scaled(f,c):return [q/r for q,r in zip(f,powers(c,len(f)-1))]
def last(P,c,w):
    K=[a*b for a,b in zip(KPOL,powers(c,7))]
    kill=[P.om,J(P.om),[z]+P.om,K,sh(P.v,w)]
    # Normalize to value 1 on v, fix the freedom to add the degree-seven row.
    M=[[p[i] if i<len(p) else z for i in range(1,8)] for p in kill+[P.v]]
    M.append([P.n11[i]*Fr(1,i**4) for i in range(1,8)])
    nu=[z]+[v[0] for v in solve(M,[[z]]*5+[[one],[z]])]
    return nu,ap(nu,sh(P.sv,w))
def linear(X):
    m,c,w3,w0,wp,w1,w2,d,k,s0,w,wb=X
    P=polrows(m); om=scaled(P.om,c); LL=[d,k,w0,wp,w1,w2,w3,s0]
    E=H.left_functionals(*LL,om)['E']
    return E+[ap(P.n11,[a*b for a,b in zip(KPOL,powers(c,7))]),last(P,c,w)[1],last(P,c,wb)[1]]
m,c,w3,w0,wp,w1,w2,d,k=Y
nu=[pair(scaled(polrows(m).om,c),mon(i)) for i in range(8)]
nodes=[z,w0,wp,w1,w2]
a=solve([[powers(x,4)[i] for x in nodes] for i in range(5)],[[nu[i+1]-w3*nu[i],nu[i+1]/(i+1)] for i in range(5)])
q=[a[3][1]*s[0]-a[3][0]*s[1] for s in a]; s0=-q[1]/q[4]
w,wb=[(1-sum(ref[i],z))/c for i in [13,12]]
print('linear seed system',flush=True)
center=newton(linear,Y+[s0,w,wb],5)
X=krawczyk(linear,center,ONE//10**220)
m,c,w3,w0,wp,w1,w2,d,k,s0,w,wb=X
P=polrows(m); L=left_half(d*Fr(399,1000),[d,k,w0,wp,w1,w2,w3,s0],scaled(P.om,c))
def mixhalf(R,i,h):
    inv=1/(1-h)
    def col(v):
        v=v[:]; v[i-1]-=h*inv*v[i]; v[i]=inv*v[i]; return v
    A=list(map(col,R.A)); A[i]=[(1-h)*a+h*b for a,b in zip(A[i],A[i-1])];R.A=A
    R.rows=[(col(r),f) for r,f in R.rows]
def right(HH):
    u,v,x6,x9,t10,th=HH; D,Z=P.D,P.Z
    R=Half(u,v,one,True)
    n7=comb((one,der(one,1)),(D,der0(1)))
    n8=comb((1-x9,der(one,2)),(-x9*D,der0(2)),(-x9*Z,der0(1)))
    for j,y,n in [(4,x6,nu6(one,x6)),(5,partner(one,D,x6),n7),(5,partner(one,D,x9),n8),(6,x9,P.n9),(6,P.g,P.n10)]:
        R.add(j,y,n)
    # Multiplication at the repeated g needs only row 9 and evaluation at 0.
    _,r,f=R.ann[-2]; coef=(P.n11[2]-P.g*P.n11[1])/f[1]
    sigma=[coef*a for a in r];sigma[0]+=P.n11[1]-coef*f[0]
    R.add(7,P.g,P.n11,{i:a/(P.g-y) for i,(a,y) in enumerate(zip(sigma[:-1],R.c[:-1]))})
    R.add(7,w,last(P,c,w)[0]);R.add(7,wb,last(P,c,wb)[0],skip=1);R.finish(6)
    R.A=[[a*c for a in r] for r in R.A];R.c=[c*x for x in R.c]
    R.rows=[(r,[a*b for a,b in zip(f,powers(c,7))]) for r,f in R.rows]
    mixhalf(R,10,t10);mixhalf(R,4,th)
    return R
H.GM=(0,1,2,3,4,5)
def nonlinear(h):
    R=right(h);return tree_equations(L,R,join(L,R))
print('six independent quadratic moments',flush=True)
h=newton(nonlinear,hidden,5); V=krawczyk(nonlinear,h,ONE//10**187)
R=right(V); S=join(L,R)

def nz(a): assert not val(a).has0()
def need(label,a): nz(a)
N=25
# Ranks and separation required by the two-half join.
for i,x in enumerate(L.c+S['y'][::-1]):
    for j,y0 in enumerate((L.c+S['y'][::-1])[:i]):
        if (i+1,j+1) not in ((5,4),(7,6),(22,21),(16,15)): nz(x-y0)
for a in L.zeta+R.zeta+S['eta']+[P.a,w-wb,P.D+1,L.F['e'][0],ev(L.F['f5'],w2)]: nz(a)
def det(M):
    """determinant by elimination (success: certified nonzero)"""
    M = [list(r) for r in M]; n = len(M); r = one
    for a in range(n):
        i = max(range(a, n), key=lambda i: abs(M[i][a].m)); M[a], M[i] = M[i], M[a]; p = M[a][a]; r = r*p
        for i in range(a+1, n): q = M[i][a]/p; M[i] = [u-q*v for u, v in zip(M[i], M[a])]
    return r
# A floating point search only chooses a minor. The determinant test uses balls.
def rowrank(rows,width):
    from itertools import combinations
    import numpy as np
    M=[list(r[:width])+[z]*max(0,width-len(r)) for r in rows]
    approx=np.array([[a.m/ONE for a in r] for r in M])
    ix=max(combinations(range(width),len(M)),key=lambda ix:abs(np.linalg.det(approx[:,ix])))
    nz(det([[r[j] for j in ix] for r in M]))
def check_levels(T,degrees):
    for k in degrees:
        rows=[f for o,r,f in T.ann if o>=k]
        # When more rows are present than needed, demonstrate full column rank.
        if len(rows)>k+1:
            rowrank(list(map(list,zip(*[r[:k+1] for r in rows]))),len(rows))
        else: rowrank(rows,k+1)
check_levels(L,[5,6,7]); check_levels(R,[5,6,7])
n7,n8,n9=[R.ann[i][2] for i in [4,5,6]]
rowrank([r[1:6] for r in (n7,n8,n9)],5)
rowrank([r[1:7] for r in (n9,P.n10,P.n11)],6)
rowrank([P.v[1:],P.h[1:]],5)
rowrank([P.v[1:],P.sv[1:],P.om[1:]],6)
Ksc=[a*b for a,b in zip(KPOL,powers(c,7))]
rowrank([q[1:] for q in [P.om,J(P.om),[z]+P.om,Ksc]],7)
nz(P.n9[1]); nz(det([[P.n9[i],P.n10[i]] for i in [1,2]]))
q2=[z,z,one,Q(-2),one]
qqp=[z,one,Q(-3),Q(2)]
nz(ap(n7,sh(qqp,V[2]))); nz(ap(n8,q2))
assert all(v.m==0==v.r for i,row in enumerate(R.A) for v in row[i:])
assert all(r[i].m==0==r[i].r for r,f in L.rows for i in ZL)
print('regular opening kernels, seed flag minors and all cross-node differences')
t = L.t; cm = lambda v: [a*b for a, b in zip(L.c, v)]; need('det [t1, t2, ct1, ct2] on stages 8..11', det([v[7:11] for v in (t[0], t[1], cm(t[0]), cm(t[1]))]))
# dimension of F_6: defects Ac^(k-1)-c^k/k and words applied to them, k + length <= 6
def defects(H_, words, stages):
    n = len(H_.c); out = []
    for w_, k_ in words:
        v = [sum((H_.A[i][j]*powers(H_.c[j], k_-1)[k_-1] for j in range(i)), z)-powers(H_.c[i], k_)[k_]*Fr(1, k_) for i in range(n)]
        for l in reversed(w_): v = [sum((H_.A[i][j]*v[j] for j in range(i)), z) for i in range(n)] if l == 'A' else [a*b for a, b in zip(H_.c, v)]
        assert len(w_)+k_ <= 6; out.append([v[i-1] for i in stages])
    s = [max(abs(e.m) for e in r) for r in out]; return [[B((e.m << 1600)//q, (e.r << 1600)//q+2) for e in r] for r, q in zip(out, s)]         # rows scaled by exact numbers q
WLEFT = [('', 2), ('A', 2), ('CA', 2), ('CCA', 2), ('', 5), ('C', 5), ('A', 5), ('', 6)]; WRIGHT = [('', 2), ('C', 2), ('CC', 2), ('CCC', 2), ('', 5), ('C', 5), ('', 6)]
need('minor of F_6, left', det(defects(L, WLEFT, range(2, 10)))); need('minor of F_6, right', det(defects(R, WRIGHT, range(2, 9))))
print('F_6 has dimension 8 (left half) and 7 (right half)')
At = [[z]*N for _ in range(N)]; eta = [one]*NL+S['eta'][::-1]; bt = S['b1']+[one]*NR
pw = [powers(v, 6) for v in L.c]; py = [powers(v, 6) for v in S['y']]; rhs = [[None]*NR for _ in range(6)]; AZ = []
for i in range(NL): At[i][:i] = L.A[i][:i]
for i in range(NR):
    rA = [sum((S['rho'][i][l]*L.A[l][j] for l in range(j+1, NL)), z) for j in range(NL)]; A2 = [R.A[j][i] if j > i else z for j in range(NR)]; AZ.append({j: -rA[j] for j in ZL})
    for l in range(6): rhs[l][i] = pair(S['f'][i], mon(l+1))*Fr(1, l+1)-sum((rA[j]*pw[j][l] for j in range(NL)), z)-sum((A2[j]*py[j][l]*S['eta'][j] for j in range(NR)), z)-sum((AZ[i][j]*pw[j][l] for j in ZL), z)
    for j in range(NR): At[N-1-i][N-1-j] = A2[j]
G = solve(S['V'], rhs)
for i in range(NR):
    for j in ZL: At[N-1-i][j] = AZ[i][j]
    for a, j in enumerate(WL): At[N-1-i][j] = G[a][i]
At = [[At[i][j]*eta[j]/eta[i] if j < i else At[i][j] for j in range(N)] for i in range(N)]; bt = [v*e for v, e in zip(bt, eta)]
isz=lambda a: a.m==0==a.r
assert all(isz(At[i][j]) for i in range(N) for j in range(i, N))

# Change the two pairs of dead seed stages as in the reference.
for i,tau in [(4,Fr(19,1000)),(6,Fr(97,1000))]:
    At[i]=[(1-tau)*a+tau*b for a,b in zip(At[i],At[i-1])]
    for row in At:
        w=row[i]/(1-tau);row[i-1]-=tau*w;row[i]=w
assert all(isz(At[i][j]) for i in range(25) for j in range(i,25))
for i in ZL: assert isz(bt[i])
profiles=[v+[q/e for q,e in zip(w,S['eta'])][::-1] for v,w in zip(L.t,S['tr'])]
enc=lambda a:[a.m-a.r,a.m+a.r]
(here/'seed27.json').write_text(json.dumps([[[enc(a) for a in row] for row in M] for M in (At,[bt],profiles)]))
print('maximum absolute distance from stored seed A',lg(max((a-b).mag() for A,B in zip(At,ref) for a,b in zip(A,B))))
