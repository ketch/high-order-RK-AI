from pathlib import Path
import os, sys, json
from fractions import Fraction
import numpy as np
from scipy.linalg import qr

here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'realization/checks/orders20_23_exact'))
from ballc import *
from ctypes import c_double
lib.inverse_mid.argtypes=[P,P,L_]; lib.inverse_mid.restype=c_int
lib.inverse_defect.argtypes=[P,P,L_]; lib.inverse_defect.restype=P
lib.approx_value.argtypes=[P]; lib.approx_value.restype=c_double
def real(x): return lib.approx_value(R(x).p)
def pick(rows,n):
    m=np.array([[real(v) for v in row] for row in rows])
    return sorted(map(int,qr(m.T,pivoting=True,mode='economic')[2][:n]))
def enc(x):
    s=mid(x).str(440,False)
    radius=(x.rad()+abs(R(s)-mid(x))).mag()*2
    return [s,radius.str(12,False)]
def dec(pair):
    m,r=map(R,pair)
    return blow(m,2*r+m.rad())
def flat(M): return [x for row in M for x in row]
def inverse(M):
    n=len(M); out=(P*(n*n))()
    assert lib.inverse_mid(out,arr(flat(M)),n)
    vals=[X(p) for p in out]
    return [vals[i*n:(i+1)*n] for i in range(n)]

def isolate(F,v0,mode,path,noise=None,radius='1e-190',slice_bits=440,wide_qr=False):
    # Each mode is independently replayable; fixed coordinates are exact decimal rationals.
    setprec(1440)
    if mode=='slice':
        setprec(slice_bits)
        f,j=jac(F,v0)
        matrix=np.array([[real(a) for a in row] for row in j])
        matrix/=np.linalg.norm(matrix,axis=1)[:,None]
        _,tri,idx=qr(matrix,mode='economic',pivoting=True)
        if len(f)>200 or wide_qr:
            lib.slice_columns.argtypes=[P,P,L_,L_]; lib.slice_columns.restype=None
            order=(L_*len(v0))()
            lib.slice_columns(order,arr(flat(j)),len(f),len(v0))
            ids=sorted(order[:len(f)])
        else:
            ids=sorted(map(int,idx[:len(f)]))
        print('Equations, coordinates, smallest diagnostic double QR diagonal:',len(f),len(v0),min(abs(tri.diagonal())),flush=True)
        fixed=[mid(x).str(145,False) for x in v0]
        path.write_text(json.dumps(dict(ids=ids,fixed=fixed,center=[fixed[i] for i in ids])))
        return
    obj=json.loads(path.read_text())
    v=[R(s) for s in obj['fixed']]; ids=obj['ids']; n=len(ids)
    def expand(x):
        vv=v.copy()
        for i,z in zip(ids,x):vv[i]=z
        return vv
    center=[mid(R(s)) for s in obj['center']]
    if noise and mode=='box':noise()
    if mode=='read':
        return expand([dec(t) for t in obj['box']])
    f,J0=jac(lambda x:F(expand(x)),center)
    Y=inverse(J0)
    if mode=='refine':
        for _ in range(5):
            f=F(expand(center))
            steps=[dot(row,f) for row in Y]
            print('Chord correction',small(biggest(steps)),flush=True)
            center=[mid(a-b) for a,b in zip(center,steps)]
        obj['center']=[v.str(400,False) for v in center]
    elif mode=='box':
        r=R(radius)
        B=[blow(x,r) for x in center]
        range_F,J=jac(lambda x:F(expand(x)),B)
        eps=X(lib.inverse_defect(arr(flat(Y)),arr(flat(J)),n))
        err=biggest([dot(row,f) for row in Y])
        print('Radius, inverse defect norm, center displacement:',radius,small(eps),small(err),flush=True)
        assert eps<R(1) and err+r*eps<r
        assert all(value.has0() for value in range_F)
        assert not (range_F[0]+R('1e-30')).has0()
        print('Control: the first equation shifted by 1e-30 excludes zero on this box.')
        bound=(err+r*eps).mag()
        obj['box']=[enc(blow(x,bound)) for x in center]
    else: raise ValueError(mode)
    path.write_text(json.dumps(obj))
