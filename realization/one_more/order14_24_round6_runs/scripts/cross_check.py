"""Consistency of the two pilots modulo p (no completeness claim).
(1) On every sampled k: Norm(tau) from the trace samples (column 6) equals the constant coefficient of the
    characteristic polynomial from the char samples, and Tr(1/tau) (column 2) equals -a_1/a_0.
(2) As rational functions: the fitted Tr(1/tau) = numerator/(modulus*other) from fit.py equals -N_1/N_0 from the
    charfit array, tested at 200 random k (f*N0 + g*N1 = 0; each test fails for a wrong identity with
    probability at least 1 - 30000/p).
usage: python3 cross_check.py WORK PRIME"""
import sys,glob,json,random,numpy as np
w,p=sys.argv[1],int(sys.argv[2])
tr={};ch={}
for f in glob.glob(f'{w}/traces-{p}-*.txt'):
    for line in open(f):
        v=list(map(int,line.split()));tr[v[0]]=v
for f in glob.glob(f'{w}/char-{p}-*.txt'):
    for line in open(f):
        v=line.split();ch[int(v[0])]=(int(v[1]),int(v[2]))
assert set(tr)==set(ch),'different accepted fibres'
bad=sum(1 for k in tr if tr[k][5]!=ch[k][0] or (tr[k][1]*ch[k][0]+ch[k][1])%p)
print('fibres compared',len(tr),'mismatches',bad)
d=json.load(open(f'{w}/points-{p}.json'));a=np.load(f'{w}/char-{p}.npy')
def ev(c,x):
    y=0
    for t in reversed(c):y=(y*x+int(t))%p
    return y
random.seed(1)
fails=0
for _ in range(200):
    x=random.randrange(p)
    g=ev(d['modulus'],x)*ev(d['other'],x)%p
    if (ev(d['numerator'],x)*ev(a[0],x)+g*ev(a[1],x))%p:fails+=1
print('random points 200, identity failures',fails)
