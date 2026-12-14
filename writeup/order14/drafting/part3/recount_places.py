import re, glob, sys
from fractions import Fraction
def hull(nu):
    # lower convex hull heights at 0..6
    n=len(nu); out=[]
    for i in range(n):
        best=Fraction(nu[i])
        for j in range(i):
            for k in range(i+1,n):
                best=min(best, Fraction((k-i)*nu[j]+(i-j)*nu[k], k-j))
        out.append(best)
    return out
PB={}; tot={}; cnt={}; mism=0; nleaf=0; byfile={}
for f in sorted(glob.glob(sys.argv[1]+'/*.log')):
    if 'norms' in f: continue
    for line in open(f):
        if 'leaf: weight' not in line: continue
        nleaf+=1
        wt=int(re.search(r'leaf: weight (\d+)',line).group(1))
        w=list(map(int,re.search(r"w' \[([^\]]*)\]",line).group(1).split(',')))
        m=list(map(int,re.search(r'cofactor orders \[([^\]]*)\]',line).group(1).split(',')))
        od=int(re.search(r'ord D_\* (\d+)',line).group(1))
        h=hull(m)
        r=[h[6-j]-h[7-j] for j in range(1,7)]
        assert r==sorted(r)
        b1=10*h[6]+2*sum((6-j)*r[j-1] for j in range(1,6))
        b2=2*sum(h[1:6])
        assert b1==b2
        bound=b2-10*w[0]-5*w[4]
        if bound!=od: mism+=1
        if od==0: continue
        if w[0] or w[4]: kind='outer'
        elif min(m)>0: kind='rank'
        else: kind='other:'+f.split('/')[-1]+':'+line.split(';')[1].split('[')[0].strip()
        tot[kind]=tot.get(kind,0)+od*wt; cnt[kind]=cnt.get(kind,0)+wt; key=(f.split("/")[-1],kind[:5]); PB[key]=PB.get(key,(0,0)); PB[key]=(PB[key][0]+wt,PB[key][1]+od*wt)
        byfile.setdefault(f.split('/')[-1],0); byfile[f.split('/')[-1]]+=od*wt
print('leaves',nleaf,'bound mismatches',mism)
print(tot); print(cnt); print(sum(tot.values())); print(byfile)
for k in sorted(PB): print(k, PB[k])
