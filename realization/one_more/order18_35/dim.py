"""dim.py OUT: dimension and degree (if 0-dim) from the leading monomials of an msolve -g 2 basis (grevlex)."""
import sys,re,itertools
s=open(sys.argv[1]).read(); vs=[v.strip() for v in re.search(r'variable order:\s+(.*)',s).group(1).split(',')]
body=s[s.index('['):].strip().rstrip(':').strip()[1:-1]; L=[]
for p in body.split(',\n') if ',\n' in body else body.split(','):
    m=re.match(r'\s*[+-]?\d*((?:\*?[A-Za-z]\w*\^\d+)*)',p).group(1); L.append({a:int(k) for a,k in re.findall(r'([A-Za-z]\w*)\^(\d+)',m)})
if any(not m for m in L): print('[1]: empty'); sys.exit()
best=0
for r in range(len(vs),0,-1):
    if any(not any(set(m)<=set(S) for m in L) for S in itertools.combinations(vs,r)): best=r; break
print('dimension',best,'basis',len(L))
if best==0:
    n=0
    def rec(i,e):
        global n
        if any(all(e.get(v,0)>=k for v,k in m.items()) for m in L): return
        if i==len(vs): n+=1; return
        k=0
        while True:
            f=dict(e); f[vs[i]]=k
            if any(all(f.get(v,0)>=kk for v,kk in m.items()) for m in L): break
            rec(i+1,f); k+=1
    rec(0,{}); print('degree',n)
    print('linear leading:',[list(m)[0] for m in L if sum(m.values())==1])
