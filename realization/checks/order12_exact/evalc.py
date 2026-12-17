# Independent evaluator of cgpt/order12-exact/rk12_19_exact.txt (own code; nothing from cgpt is imported).
import sys, mpmath as mp
mp.mp.dps = 140
lines = open(sys.argv[1]).read().split('\n')
P=None; roots={}; prog=[]; outs={}
for L in lines:
    t=L.split()
    if not t or t[0].startswith('#'): continue
    if t[0]=='P': P=[int(x) for x in t[1:]]
    elif t[0]=='root': roots[t[1]]=(mp.mpf(t[2]),mp.mpf(t[3]))
    elif t[0]=='out': outs[t[1]]=int(t[2])
    else: prog.append(t)
def run(inp):
    R=[]; k=0
    for t in prog:
        op=t[0]
        if op=='input': R.append(inp[k]); k+=1
        elif op=='const': R.append(mp.mpf(mp.fraction(*map(int,t[1].split('/'))) if '/' in t[1] else int(t[1])))
        else:
            x,y=R[int(t[1])],R[int(t[2])]
            R.append(x+y if op=='+' else x-y if op=='-' else x*y if op=='*' else x/y)
    return R
Pf=lambda x: mp.polyval(P,x)
d=mp.findroot(Pf, roots['d'], solver='anderson'); 
lo,hi=roots['d']; assert lo<d<hi
def fq(z): return run([d,z,mp.mpf('0.5')])[outs['quadratic']]
z=mp.findroot(fq, roots['z'], solver='anderson'); lo,hi=roots['z']; assert lo<z<hi
def ft(h): return run([d,z,h])[outs['tail']]
lo,hi=roots['h']; print('tail at ends', mp.nstr(ft(lo),5), mp.nstr(ft(hi),5))
h=mp.findroot(ft,(lo,hi),solver='anderson'); assert lo<=h<=hi
print('d',mp.nstr(d,20),'z',mp.nstr(z,20),'h',mp.nstr(h,25))
R=run([d,z,h])
s=19; A=[[mp.mpf(0)]*s for _ in range(s)]; b=[mp.mpf(0)]*s
for i in range(2,s+1):
    for j in range(1,i):
        key=f'a{i}_{j}'
        if key in outs: A[i-1][j-1]=R[outs[key]]
for i in range(1,s+1): b[i-1]=R[outs[f'b{i}']]
# compare with archived decimals
ref={}
for L in open(sys.argv[2]):
    t=L.split()
    if not t or t[0].startswith('#'): continue
    if t[0]=='a': ref[('a',int(t[1]),int(t[2]))]=mp.mpf(t[3])
    elif t[0]=='b': ref[('b',int(t[1]))]=mp.mpf(t[2])
mx=0
for k,v in ref.items():
    w=A[k[1]-1][k[2]-1] if k[0]=='a' else b[k[1]-1]
    mx=max(mx,abs(w-v))
print('entries in ref',len(ref),'max diff vs archive',mp.nstr(mx,5))
nz=sum(1 for i in range(s) for j in range(i) if A[i][j]!=0)
print('nonzero a',nz,'max|a|',mp.nstr(max(abs(A[i][j]) for i in range(s) for j in range(s)),6))
with open(sys.argv[3],'w') as f:
    for i in range(s):
        for j in range(i): f.write(f'a {i+1} {j+1} {mp.nstr(A[i][j],130)}\n')
    for i in range(s): f.write(f'b {i+1} {mp.nstr(b[i],130)}\n')
if len(sys.argv) > 4:                       # optional: write the real point (d, z, h) at 135 digits
    with open(sys.argv[4], 'w') as f:
        for k, v in (('d', d), ('z', z), ('h', h)): f.write('%s %s\n' % (k, mp.nstr(v, 135)))
