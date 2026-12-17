# Supervisor check of cgpt/order13-exact/rk13_22_exact.txt (own code; nothing from cgpt is run or imported).
# Solve eq1..eq7 = 0 by Newton from the center of the stored box, at DPS digits; check the zero lies in the box;
# compare the tableau with the archive; write the tableau. usage: eval13.py CIRCUIT ARCHIVE OUT DPS
import sys, mpmath as mp
from fractions import Fraction as Fr
src, arch, out, dps = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
mp.mp.dps = dps
prog=[]; outs={}; roots={}; names=[]
for L in open(src):
    t=L.split()
    if not t or t[0].startswith('#'): continue
    if t[0]=='root': roots[t[1]]=(Fr(t[2]),Fr(t[3])); names.append(t[1])
    elif t[0]=='out': outs[t[1]]=int(t[2])
    else: prog.append(t)
def q2m(x): return mp.mpf(x.numerator)/x.denominator
def run(inp, upto=None):
    R=[]; k=0
    for ri,t in enumerate(prog):
        op=t[0]
        if op=='input': R.append(inp[k]); k+=1
        elif op=='const': R.append(q2m(Fr(t[1])))
        else:
            x,y=R[int(t[1])],R[int(t[2])]
            R.append(x+y if op=='+' else x-y if op=='-' else x*y if op=='*' else x/y)
        if upto is not None and ri>=upto: break
    return R
neq=[outs['eq%d'%i] for i in range(1,8)]; top=max(neq)
F=lambda *v: [run(list(v),top)[e] for e in neq]
x0=[q2m((roots[n][0]+roots[n][1])/2) for n in names]
print('inputs in order', names, 'widths', [float(roots[n][1]-roots[n][0]) for n in names])
print('|F(center)|', mp.nstr(max(abs(v) for v in F(*x0)),3))
x=mp.findroot(F, x0, tol=mp.mpf(10)**(-dps+15), maxsteps=50)
x=[x[i] for i in range(7)]
print('|F(root)|', mp.nstr(max(abs(v) for v in F(*x)),3))
for n,v in zip(names,x):
    lo,hi=roots[n]; inside = q2m(lo) < v < q2m(hi)
    print('  %-4s %s inside box: %s' % (n, mp.nstr(v,20), inside))
# Jacobian condition at the root (numerical)
J=mp.matrix(7,7); h=mp.mpf(10)**(-dps//3)
f0=F(*x)
for j in range(7):
    xp=list(x); xp[j]+=h; fp=F(*xp)
    for i in range(7): J[i,j]=(fp[i]-f0[i])/h
print('smallest singular value of the Jacobian ~', mp.nstr(min(mp.svd_r(J,compute_uv=False)),3))
R=run(x)
s=22; A=[[mp.mpf(0)]*s for _ in range(s)]; b=[mp.mpf(0)]*s
for i in range(2,s+1):
    for j in range(1,i): A[i-1][j-1]=R[outs['a%d_%d'%(i,j)]]
for i in range(1,s+1): b[i-1]=R[outs['b%d'%i]]
for i in range(1,s+1):
    assert abs(R[outs['c%d'%i]]-mp.fsum(A[i-1]))<mp.mpf(10)**(-dps+20)
ref={}
for L in open(arch):
    t=L.split()
    if not t or t[0].startswith('#'): continue
    if t[0]=='a': ref[('a',int(t[1]),int(t[2]))]=mp.mpf(t[3])
    elif t[0]=='b': ref[('b',int(t[1]))]=mp.mpf(t[2])
mx=max(abs((A[k[1]-1][k[2]-1] if k[0]=='a' else b[k[1]-1])-v) for k,v in ref.items())
print('archive entries', len(ref), 'max diff', mp.nstr(mx,3), '| c outputs = row sums | max |a|', mp.nstr(max(abs(A[i][j]) for i in range(s) for j in range(s)),8))
with open(out,'w') as f:
    f.write('# tableau from cgpt/order13-exact/rk13_22_exact.txt evaluated at %d digits (eval13.py)\n' % dps)
    for i in range(s):
        for j in range(i): f.write('a %d %d %s\n' % (i+1,j+1,mp.nstr(A[i][j],dps-20)))
    for i in range(s): f.write('b %d %s\n' % (i+1, mp.nstr(b[i],dps-20)))
