"""Projective elimination at a fixed physical central node, including boundary kernels."""
from central_matrix import forms,matrices
from rational import *
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,os
from records import record
from itertools import combinations
def save(mat,path):
    with path.open('w') as out:
        for row in mat:out.write(' '.join(map(str,row))+'\n')
def residue(M,N,t,p):
    A=[[(x+t*y)%p for x,y in zip(row,v)] for row,v in zip(M,N)]
    import numpy as np
    # The shared finite-field routine returns an exact reduced row echelon basis.
    import ctypes as ct
    lib=ct.CDLL(os.environ['QUOTIENT_LIB'])
    lib.rref.argtypes=[ct.POINTER(ct.c_uint64),ct.c_long,ct.c_long,ct.c_long]
    lib.rref.restype=ct.c_long
    tab=np.array(A,dtype=np.uint64);r=lib.rref(tab.ctypes.data_as(ct.POINTER(ct.c_uint64)),len(A),len(A),p)
    if r!=len(A)-1:return
    rows=tab[:r].tolist();piv=[next(i for i,y in enumerate(row) if y) for row in rows]
    z,=set(range(len(A)))-set(piv)
    out=[0]*len(A);out[z]=1
    for j,row in zip(piv,rows):out[j]=-row[z]%p
    return out
def shape(mons,V,p):
    if V is None:return
    for i in range(5):
        if V[mons.index(5*8**i)]:
            f=[V[mons.index(4*8**i+8**j)] for j in range(5)]
            return f
def run(w):
    from prefix import diagnostics
    prog=os.environ.get('CENTRAL_DET','./end_checks/central-det')
    with TemporaryDirectory(dir=os.environ.get('TMPDIR','.')) as tmp:
        path=Path(tmp)
        families=[matrices(w,side) for side in (False,True)]
        for j,(mons,M,N) in enumerate(families):save(M+N,path/str(j))
        raw=subprocess.check_output([prog,str(path/'0')],text=True)
        total=0;nonlinear=[]
        for row in raw.splitlines():
            e,H=row.split(' ',1);e=int(e);H=pol(H);degree=H.deg()[0]
            total+=e*degree
            if degree>1:nonlinear.append((degree,e))
            record('central-'+str(w).replace('/','_'),'projective_pencil',factor=str(H),multiplicity=e)
            if degree==1:
                T=S.sympify(str(H));a0,=T.free_symbols;t=S.solve(T,a0)[0]
                for j,(mons,M,N) in enumerate(families):
                    ans=list(map(int,subprocess.check_output([prog,str(path/str(j)),str(t.p),str(t.q)],text=True).split()))
                    boundary=[i for i in (0,4) if mons.index(5*8**i) in ans[1:]]
                    if boundary:
                        print('[X] central projection',w,'rational root',t,'multiplicity',e,'rank',ans[0],'side',j,'outer coefficient forced zero',boundary,flush=True)
                        break
                else:raise AssertionError(('unresolved rational root',t))
                continue
            done=False
            for pp in S.primerange(1009,3000):
                p=int(pp)
                for t in linear_places(H,p):
                    fg=[shape(mons,residue(M,N,t,p),p) for mons,M,N in families]
                    if any(v is None or not v[0] or not v[-1] for v in fg):continue
                    f,g=fg;ww=w.numerator*pow(w.denominator,-1,p)%p
                    if w==Fraction(2,3):
                        from one_variable_prefix import projective_test,opposite_moments
                        outcome=projective_test(opposite_moments(g,ww,p),p)
                        assert outcome==([7,12,15],0,0)
                        print('[X] univariate necessary prefix degrees and gcd degrees',outcome,flush=True)
                    if diagnostics([0]+f,[0]+g,ww,p,zero_edge=False,controls=True):continue
                    print('[X] central projection',w,'orbit degree',degree,'place',p,t,'all eight left prefixes fail',flush=True)
                    done=True;break
                if done:break
            assert done
        assert total==70
        assert sorted(nonlinear)==([(16,1),(20,1)] if w==Fraction(1,2) else [(40,1)])
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]));run(Fraction(sys.argv[1]))
