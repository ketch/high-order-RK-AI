"""Coefficient extraction and checks for the improved divisor estimate."""
import sympy as S
from itertools import permutations
a,b,H,G,M,Z=S.symbols('a b H G M Z')
def hh(n,l,r): # complete homogeneous polynomial on l copies of a, r copies of b
    return sum(S.binomial(l+j-1,j)*S.binomial(r+n-j-1,n-j)*a**j*b**(n-j) for j in range(n+1))
def top(f,x=a,y=b,i=3,j=5):
    return S.expand(f).coeff(x,i).coeff(y,j)
inc=hh(3,3,1);out=hh(4,1,2)
assert inc==10*a**3+6*a*a*b+3*a*b*b+b**3
D=sum((M+Z)**i*H**(4-i) for i in range(5))*(M+3*G)
area=top(D,M,Z,2,1);cut=top(D,M,Z,3,1)
assert area==2*H**2+9*H*G and cut==3*H+12*G
coeffs=[top(a*inc*out),top(hh(4,2,1)*out),top(inc*hh(5,1,1))]
assert coeffs==[45,40,20]
f,w,d=[t*87 for t in coeffs]
c=int(cut.subs({H:3,G:1}))*coeffs[0]
print('opening classes',area,cut,'degrees f,w,d,c',f,w,d,c)
# In the residue calculation o[j-1] bounds c^(j-1)n_j.
# Both M and U satisfy these lower bounds. At j=1 the zeroth moment
# and G have order at least m.
def correction(o):
    m=min(o)
    assert all(o[i]<=1+(o[i-1] if i else m) for i in range(6))
    v=[o,[m]+o[:5],[m,m]+o[:4]]
    return min(sum(v[i//2][j] for i,j in enumerate(s)) for s in permutations(range(6)))-6*m
gains=[correction(o) for o in [[0,1,2,3,4,5],[2,1,2,3,4,5],[3,4,2,3,4,5]]]
assert gains==[9,5,3]
saved=sum(x*y for x,y in zip(gains,[122,80,24]))
trace=3*(6*f+w-saved)
basis=17*420+7*c+2*d
fibres=int((trace+basis+324*54)//324)+1
assert (trace,basis,fibres)==(76200,17235,343)
print('savings',gains,saved,'trace',trace,'basis',basis,'fibres',fibres)
# Independent check of the identities at j=1.
A=[0,54,-675,3300,-7425,7722,-3003,0]
B=[0,-54,1350,-9900,29700,-38610,18018]
gamma=[0,1566,-26550,148500,-362340,398970,-162162]
for j in range(1,7):
    assert B[j]==-j*A[j]
    assert gamma[j]==A[1]*A[j]+(j+1)*A[j+1]

