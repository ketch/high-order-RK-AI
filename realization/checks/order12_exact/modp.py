# Evaluate the circuit over F_p (own code), find F_p-points with P(d)=quadratic=tail=0, write tableaux for spancheck mod p.
import os, sys, numpy as np
p=int(sys.argv[2]); src=sys.argv[1]
P=None; prog=[]; outs={}
for L in open(src):
    t=L.split()
    if not t or t[0].startswith('#'): continue
    if t[0]=='P': P=[int(x) for x in t[1:]]
    elif t[0] in ('root',): pass
    elif t[0]=='out': outs[t[1]]=int(t[2])
    else: prog.append(t)
def inv(x):
    r=np.ones_like(x); e=p-2; b=x.copy()
    while e:
        if e&1: r=r*b%p
        b=b*b%p; e>>=1
    return r
def cmod(s):
    if '/' in s:
        n,dd=map(int,s.split('/')); return n%p*pow(dd%p,p-2,p)%p
    return int(s)%p
def need(o):
    nd=set([o]); 
    for r in range(o,-1,-1):
        if r in nd and prog[r][0] in '+-*/': nd.add(int(prog[r][1])); nd.add(int(prog[r][2]))
    return nd
def run(inp,n,o=None):
    R=[]; k=0; bad=np.zeros(n,bool); nd=need(o) if o is not None else None
    for ri,t in enumerate(prog):
        if o is not None and ri>o: break
        op=t[0]
        if op=='input': R.append(np.broadcast_to(np.asarray(inp[k],np.int64)%p,(n,)).copy()); k+=1
        elif op=='const': R.append(np.full(n,cmod(t[1]),np.int64))
        else:
            x,y=R[int(t[1])],R[int(t[2])]
            if op=='+': R.append((x+y)%p)
            elif op=='-': R.append((x-y)%p)
            elif op=='*': R.append(x*y%p)
            else:
                if nd is None or ri in nd: bad|=(y==0)
                R.append(x*inv(y)%p)
    return R,bad
xs=np.arange(p,dtype=np.int64)
v=np.zeros(p,np.int64)
for c in P: v=(v*xs+c%p)%p
dr=[int(x) for x in xs[v==0]]
pts=[]
for d in dr:
    R,bad=run([d,xs,0],p,outs['quadratic']); q=R[outs['quadratic']]
    zs=[int(x) for x in xs[(q==0)&~bad]]; print(" d",d,"z roots",zs,"bad",int(bad.sum()))
    for z in zs:
        R,bad=run([d,z,xs],p,outs['tail']); tl=R[outs['tail']]
        hs=[int(x) for x in xs[(tl==0)&~bad]]; print("  z",z,"h roots",hs,"bad",int(bad.sum()),"zeros incl bad",int((tl==0).sum()))
        for h in hs: pts.append((d,z,h))
print('p',p,'d roots',dr,'points',pts)
for n,(d,z,h) in enumerate(pts):
    R,bad=run([d,z,np.int64(h)],1)
    assert not bad.any()
    with open(os.path.join(sys.argv[3],f'mod{p}_{n}.txt'),'w') as f:
        f.write(f'# circuit point mod {p}: d={d} z={z} h={h}\n')
        for i in range(2,20):
            for j in range(1,i):
                k=f'a{i}_{j}'
                val=int(R[outs[k]][0]) if k in outs else 0
                f.write(f'a {i} {j} {val}\n')
        for i in range(1,20): f.write(f'b {i} {int(R[outs[f"b{i}"]][0])}\n')
