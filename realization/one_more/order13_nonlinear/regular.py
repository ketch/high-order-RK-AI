"""regularity of the zero: singular values of the scaled Jacobian of the reduced system (11 equations, rank 10, 11 unknowns), and the tangent of the family"""
import sys; pass
from hp13 import *
mp.dps=60; L=[l for l in open(sys.argv[1])]; Y=arr([mpf(x) for x in L[1].split(':')[1].split()]); C=mpf(L[2].split('=')[1]); e=evaluate(Y,C)['e']; h=mpf(10)**-20; J=[]
for j in range(11): A=Y.copy();A[j]+=h;B=Y.copy();B[j]-=h; J.append((evaluate(A,C)['e']-evaluate(B,C)['e'])/(2*h)*(1+abs(Y[j])))
J=np.array(J,dtype=object).T; n=arr([mp.sqrt(sum(v*v for v in r)) for r in J]); J=J/n[:,None]; G=mp.matrix((J.dot(J.T)).tolist()); ev=mp.eigsy(G,eigvals_only=True); print('residual',mp.nstr(max(abs(v) for v in e),3)); print('singular values of the row-scaled Jacobian',[mp.nstr(mp.sqrt(abs(v)),4) for v in ev])
