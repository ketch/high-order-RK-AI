"""Common projective normalization of sampled characteristic polynomials.
This is interpolation modulo p. Completeness needs an independent certificate."""
from pathlib import Path
import argparse
import ctypes as ct
import numpy as np
import interpolation as ip

def read_chunks(paths):
    # Avoid holding the samples as a nested list of Python integers.
    parts=[]
    for path in paths:
        a=np.fromfile(path,sep=' ',dtype=np.uint64)
        assert a.size%326==0
        parts.append(a.reshape(-1,326))
    return np.concatenate(parts).T.copy()

def fit(rows,p,margin=48):
    ip.prime=p
    x=rows[0]
    assert len(np.unique(x))==len(x) and max(x)<p and len(x)>margin+8 and np.all(rows[-1]==1)
    n=(len(x)-margin)//2*2
    y=np.zeros_like(x)
    for v in rows[1:]:y=(y*131+v)%p
    pair=ip.fit(x,y,n)
    if pair is None:raise ValueError('more samples needed')
    size=max(map(len,pair));den=np.array(pair[1],dtype=np.uint64)
    print('proposed max degree',size-1,'common denominator degree',len(den)-1,flush=True)
    ip.lib.numerator.argtypes=[ip.P,ip.P,ip.I,ip.P,ip.I,ip.I,ip.P]
    ptr=lambda a:a.ctypes.data
    out=np.empty((len(rows)-1,size),dtype=np.uint32)
    num=np.zeros(size,dtype=np.uint64)
    for j,row in enumerate(rows[1:]):
        ip.lib.numerator(ptr(x),ptr(row),size,ptr(den),len(den),p,ptr(num))
        if not ip.lib.check(ptr(x),ptr(row),len(x),ptr(num),size,ptr(den),len(den),p):
            raise ValueError('failed common denominator or degree bound at coefficient '+str(j))
        out[j]=num
    print('all',len(out),'coefficients agree at',len(x),'fibres',flush=True)
    return out

def synthetic():
    # At k=37 a zero and a pole coincide. The norm is identically one.
    p=1009
    xs=np.arange(100,250,dtype=np.uint64)
    rows=[xs,np.ones_like(xs),np.array([(-int(t)+37-pow(int(t)-37,-1,p))%p for t in xs],dtype=np.uint64),np.ones_like(xs)]
    out=fit(np.stack(rows),p)
    assert out.tolist()==[[p-37,1,0],[(-37**2-1)%p,74,p-1],[p-37,1,0]]
    print('zero and pole above 37 recovered although norm is constant')
    rows[1][-1]+=1
    try:fit(np.stack(rows),p)
    except ValueError:print('held-out perturbation rejected')
    else:raise AssertionError('incorrect perturbed sample accepted')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('out',type=Path,nargs='?')
    ap.add_argument('files',type=Path,nargs='*')
    ap.add_argument('--prime',type=int,default=1000003)
    args=ap.parse_args()
    if not args.out:synthetic()
    else:
        a=fit(read_chunks(args.files),args.prime)
        np.save(args.out,a,allow_pickle=False)
