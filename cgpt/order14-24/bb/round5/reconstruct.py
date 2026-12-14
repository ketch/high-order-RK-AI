"""Reconstruct the rational inverse trace. A separate exact identity check is required."""
import argparse
import ctypes as ct
import gzip
from denominator import common_scale
import sys
if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
from pathlib import Path
import subprocess
import numpy as np
from sympy import nextprime

parser=argparse.ArgumentParser()
parser.add_argument('work',type=Path,help='directory containing trace, interp.so and Ia')
parser.add_argument('out',type=Path)
parser.add_argument('--state',choices=['Ia','Ib','IIa'],default='Ia')
parser.add_argument('--cache',type=Path,help='reuse independently generated prime residues')
parser.add_argument('--prime-range',type=int,nargs=2,metavar=('BEGIN','END'),help='only generate this range of zero-based prime indices for the cache')
parser.add_argument('--limit',type=int,default=2000)
args=parser.parse_args()
state=args.state
sheets,dd,dn={'Ia':(18,439,477),'Ib':(54,2409,2501),'IIa':(54,2341,2433)}[state]
if args.cache:args.cache.mkdir(parents=True,exist_ok=True)
if args.prime_range and not args.cache:parser.error('--prime-range requires a cache')

w=args.work.resolve()
lib=ct.CDLL(str(w/'interp.so'))
P=ct.c_void_p; I=ct.c_long
lib.interpolate.argtypes=[P,P,I,I,P,P]
lib.check.argtypes=[P,P,I,P,I,P,I,I]
lib.numerator.argtypes=[P,P,I,P,I,I,P]
def ptr(a):return a.ctypes.data
def modular(p):
    dest=args.cache/(state+'-'+str(p)+'.npy') if args.cache else None
    if dest and dest.exists():return list(map(int,np.load(dest,allow_pickle=False)))
    n=2*(dn+1)+4
    run=subprocess.run([w/'trace',w/state,str(p),'2',str(n+38),'reciprocal'],capture_output=True,check=True)
    arr=np.fromstring(run.stdout,sep=' ',dtype=np.uint64).reshape(-1,sheets+1).T.copy()
    x=arr[0]
    if len(x)<=n+5:return None
    y=np.zeros_like(x)
    for component in arr[1:]:y=(131*y+component)%p
    f=np.zeros(n,dtype=np.uint64);h=f.copy()
    lib.interpolate(ptr(x),ptr(y),n,p,ptr(f),ptr(h))
    if any(h[dd+1:]) or h[dd]!=1 or any(f[dn+1:]):return None
    h=h[:dd+1];parts=[h]
    for y in arr[1:]:
        v=np.zeros(dn+1,dtype=np.uint64)
        lib.numerator(ptr(x),ptr(y),len(v),ptr(h),len(h),p,ptr(v))
        if not lib.check(ptr(x),ptr(y),len(x),ptr(v),len(v),ptr(h),len(h),p):return None
        parts.append(v)
    result=np.concatenate(parts).astype(np.uint32)
    if dest:
        import tempfile
        with tempfile.NamedTemporaryFile(dir=args.cache,delete=False,suffix='.npy') as fp:
            np.save(fp,result);tmp=Path(fp.name)
        tmp.replace(dest)
    return list(map(int,result))
def write(z):
    with gzip.GzipFile(filename=str(args.out),mode='wb',mtime=0) as f:
        f.write((' '.join(map(str,z[:dd+1]))+'\n').encode())
        for j in range(sheets):
            off=dd+1+j*(dn+1);f.write((' '.join(map(str,z[off:off+dn+1]))+'\n').encode())
M=1;res=[];p=1000000000
for k in range(1,(args.prime_range[1] if args.prime_range else args.limit)+1):
    p=int(nextprime(p))
    if args.prime_range and k<=args.prime_range[0]:continue
    vec=modular(p)
    if args.prime_range:
        print('prime',p,'usable',vec is not None,flush=True);continue
    if vec is None:continue
    if not res:res=[0]*len(vec)
    inv=pow(M,-1,p)
    res=[a+M*(((b-a%p)*inv)%p) for a,b in zip(res,vec)]
    M*=p
    if k%20:continue
    proposal=common_scale(res,M)
    if proposal is not None:
        z,den=proposal
        fresh_prime=int(nextprime(p));fresh=modular(fresh_prime)
        if fresh and den%fresh_prime and len(z)==len(fresh) and all((v-den*b)%fresh_prime==0 for v,b in zip(z,fresh)):
            write(z);print('reconstructed',k,'primes, bits',max(abs(a).bit_length() for a in z),'scale bits',den.bit_length(),flush=True);break
    print('primes',k,'modulus bits',M.bit_length(),flush=True)
else:
    if not args.prime_range:raise RuntimeError('no reconstruction within the specified prime count')
