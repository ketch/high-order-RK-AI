"""Recover the two shapes in a single degree-40 rational function-field representation."""
from pathlib import Path
from math import comb
from hashlib import sha256
import ctypes as ct
import os, pickle, sys, subprocess
import numpy as np
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'last_pair'))
from a2_global_norm import Sampler,evaluate,h
from a2_hyper import coefficients
from a2_quartic_sections import save
from central_matrix import global_forms

def reflect(row):
    return [(-1)**i*sum(comb(j,i)*v for j,v in enumerate(row) if j>=i) for i in range(len(row))]

def hyperplane(work):
    samples=[]
    for w in range(5):
        tensors=coefficients(global_forms(w))
        samples.append([[sum(c*v for c,v in zip(h,col)) for col in row] for row in tensors])
    differences=[]
    while samples:
        differences.extend(samples[0])
        samples=[[[b-a for a,b in zip(r,s)] for r,s in zip(U,V)] for U,V in zip(samples,samples[1:])]
    data=work/'hyperplane-input'
    save(differences,data)
    text=subprocess.check_output([os.environ['SECTION_DET'],str(data),'70','175','4'],text=True)
    w=sp.Symbol('a')
    raw=sp.Poly(text.replace('^','**'),w,domain=sp.QQ)
    G=raw.exquo(sp.Poly(w**30*(w-1)**20,w)).clear_denoms(convert=True)[1].primitive()[1]
    H=list(map(int,G.all_coeffs()[::-1]))
    assert len(H)==126 and H[0] and sum(H)
    (work/'hyperplane').write_text(' '.join(map(str,H)))
    print('[X] the raw hyperplane determinant has endpoint orders 30 and 20; both divided hyperplane norms are units at both endpoints')

def horner(C,w,p):
 s=0
 for u in C[::-1]:s=(s*w+u)%p
 return s
def modular_cover(p,H):
 t=Sampler(p); lib=ct.CDLL(os.environ['COORDINATE_LIB']);ptr=ct.c_void_p
 lib.coordinate.argtypes=[ptr,ct.c_ulong,ptr];lib.coordinate.restype=None
 t.lib.interpolate.argtypes=[ptr,ptr,ct.c_long,ct.c_ulong,ptr]
 xs=[];vs=[]
 for w in range(2,1000):
  rows=evaluate(t.rows,w,p);out=np.empty((11,40),dtype=np.uint64)
  status=t.lib.fibre(rows.ctypes.data,t.roots.ctypes.data,p,out.ctypes.data)
  if status!=1:continue
  f,g=horner(H,1-w,p),horner(H,w,p)
  if not f*g:continue
  pr=np.empty_like(out);lib.coordinate(out.ctypes.data,p,pr.ctypes.data)
  pr[:6]=(pr[:6]*f)%p
  pr[6:]=(pr[6:]*(f*g%p))%p
  xs.append(w);vs.append(pr)
  if len(xs)==253:break
 X=np.array(xs,dtype=np.uint64)
 Y=np.ascontiguousarray(np.array(vs).transpose(1,2,0))
 res=np.zeros((11,40,251),dtype=np.uint64)
 for i,block in enumerate(Y):
  n=126 if i<6 else 251
  for j,v in enumerate(block):
   dest=res[i,j]
   t.lib.interpolate(X.ctypes.data,v.ctypes.data,n,p,dest.ctypes.data)
   for k in range(251,253):assert horner(list(map(int,dest[:n])),xs[k],p)==int(v[k])
 return res

def recover(work,first,last):
    H=list(map(int,(work/'hyperplane').read_text().split()))
    primes=list(sp.primerange(100000000,100020000))
    for j in range(first,last):
        p=int(primes[j]);arr=modular_cover(p,H)
        np.save(work/('cover-%d.npy'%p),arr)
    print('[M] 253 separated fibres per reconstruction prime, prime indices',first,'through',last-1)

def assemble(work):
    H=list(map(int,(work/'hyperplane').read_text().split()))
    Z=np.zeros((11,40,251),dtype=object);M=1
    for f in sorted(work.glob('cover-*.npy')):
        prime=int(f.stem.split('-')[1]);v=np.load(f).astype(object)
        Z+=M*(((v-Z%prime)*pow(M,-1,prime))%prime);M*=prime
    Z=(2*Z+M//2)%M-M//2
    arrays=[[[int(x) for x in r[:126 if k<6 else 251]] for r in A] for k,A in enumerate(Z)]
    arrays[0].append([2*c for c in reflect(H)])
    with (work/'cover.pkl').open('wb') as fp:pickle.dump((H,arrays),fp)
    with (work/'integer-system').open('w') as out:
        for A in [*arrays,[H]]:
            print(len(A),len(A[0]),file=out)
            for row in A:print(*row,file=out)
        for U,V in zip(global_forms(0),global_forms(1)):
            print(*[u for row in U for u in row],file=out)
            print(*[b-a for r,s in zip(U,V) for a,b in zip(r,s)],file=out)
    # No constant section is a generic component. The leading coefficient
    # and the discriminant are units at the indicated rational test fibre.
    from a2_global_norm import partners,y
    from fractions import Fraction
    p=1000003;w=2;X=sp.Symbol('X')
    P=sp.Poly.from_list([horner(row,w,p) for row in reversed(arrays[0])],X,modulus=p)
    assert P.degree()==40 and P.gcd(P.diff()).degree()==0
    for j,v in enumerate(partners):
        for shape in (v,[int(i==j) for i in range(5)]):
            q=Fraction(sum(a*b for a,b in zip(shape,y)),sum(a*b for a,b in zip(shape,h)))
            assert P.eval(q.numerator*pow(q.denominator,-1,p)%p)
    print('[X] at w=2 the degree-40 separating polynomial is squarefree and avoids every constant value, witnessed at 1000003')
    print('[X] SHA-256 of the integer bivariate certificate',sha256((work/'integer-system').read_bytes()).hexdigest())

if __name__=='__main__':
    action=sys.argv[1]; work=Path(sys.argv[2])
    if action=='hyperplane':hyperplane(work)
    elif action=='batch':recover(work,int(sys.argv[3]),int(sys.argv[4]))
    elif action=='assemble':assemble(work)
    else:raise ValueError(action)
