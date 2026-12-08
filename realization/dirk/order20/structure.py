"""structure.py FILE K_MAX STAGES (copy of ../order18/structure.py; the lines on t and (T) apply to 32 stages only): dimensions and supports of the defect spaces of the whole tableau, from the file alone (150 digits).
F_k = {sum a_w w(A,C)1 : |w| <= k, sum a_w w(J,t)1 = 0}; generators: kAC^{k-1}1-C^k1, AF_{k-1}, CF_{k-1}."""
import sys
from mpmath import mp, mpf
mp.dps=150; f=sys.argv[1]; kmax=int(sys.argv[2]) if len(sys.argv)>2 else 9; n=int(sys.argv[3]); tol=mpf(10)**-85
def load(f):
    A=[[mpf(0)]*n for _ in range(n)]; b=[mpf(0)]*n
    for l in open(f):
        w=l.split()
        if w and w[0]=='a': A[int(w[1])-1][int(w[2])-1]=mpf(w[3])
        if w and w[0]=='b': b[int(w[1])-1]=mpf(w[2])
    return A,b
A,b=load(f); c=[sum(r) for r in A]; live=[i for i in range(n) if b[i]!=0]; Z=[i for i in range(n) if b[i]==0]
print('zero weights: stages',[i+1 for i in Z])
def reduce_rows(rows,piv,v):
    for p,r in zip(piv,rows):
        if v[p]!=0:
            q=v[p]; v=[x-q*y for x,y in zip(v,r)]
    m=max(abs(x) for x in v)
    return v,m
def add(rows,piv,v,t):
    s=max(abs(x) for x in v)
    if s==0: return False
    v=[x/s for x in v]; v,m=reduce_rows(rows,piv,v)
    if m<t: return False
    p=max(range(len(v)),key=lambda i:abs(v[i])); q=v[p]; v=[x/q for x in v]; rows.append(v); piv.append(p); return True
def run(A,c,one,name):
    pw=[]; v=list(one)
    for k in range(kmax+1): pw.append(v); v=[x*y for x,y in zip(c,v)]
    F=[];Fp=[];dims=[];out={}
    new=[]
    for k in range(1,kmax+1):
        # generators of F_k: A F_{k-1}, C F_{k-1}, F_{k-1}, k A C^{k-1}1 - C^k 1
        gens=[[k*sum(A[i][j]*pw[k-1][j] for j in range(n))-pw[k][i] for i in range(n)]]
        for x in new: gens+= [[sum(A[i][j]*x[j] for j in range(n)) for i in range(n)],[c[i]*x[i] for i in range(n)]]
        new=[]
        for g in gens:
            if max(abs(x) for x in g)<tol: continue
            if add(F,Fp,g,tol): new.append(F[-1])
        dims.append(len(F)); out[k]=[list(x) for x in F]
    print(name,'d_1..d_%d ='%kmax,dims); return out
o=run(A,c,[mpf(1)]*n,'columns')
def rank(vs):
    R=[];p=[]
    for v in vs:
        if max(abs(x) for x in v)>tol: add(R,p,v,tol)
    return len(R)
for k in range(3,kmax+1): print('F_%d: largest entry on live stages %.1e, rank on live stages %d, rank on Z %d'%(k,float(max(abs(x[i]) for x in o[k] for i in live)),rank([[x[i] for i in live] for x in o[k]]),rank([[x[i] for i in Z] for x in o[k]])))
m=o[3][0]; q=[x*x for x in m]
print('m^2 in F_6:',rank(o[6]+[q])==rank(o[6]),' m^2 in F_5:',rank(o[5]+[q])==rank(o[5]))
ts=o[8]
# live parts: t spans F_8 on the live stages
t=max(ts,key=lambda x:max(abs(x[i]) for i in live)); t=[t[i] if i in live else mpf(0) for i in range(n)]
if n==32: w=max(abs(sum(b[i]*t[i]*x[i] for i in live))/sum(abs(b[i]*t[i]*x[i]) for i in live) for x in o[9] if max(abs(x[i]) for i in live)>1e-60)
if n==32: print('largest |sum b t x| (relative), x in F_9: %.1e'%float(w))
# rows: bA = b(1-c); transposed and reversed tableau scaled by b
d=[sum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j]) for j in range(n)]; print('max |bA - b(1-c)| = %.1e'%float(max(map(abs,d))))
At=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; ct=[1-c[n-1-i] for i in range(n)]; run(At,ct,[b[n-1-i] for i in range(n)],'rows')
