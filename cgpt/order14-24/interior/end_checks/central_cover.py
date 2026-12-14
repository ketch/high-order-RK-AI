"""Check the exceptional middle-node set for the projective central system."""
from central_matrix import matrices
from central_slice import save
from rational import pol,a
from pathlib import Path
from tempfile import TemporaryDirectory
from records import record
import os,sys,subprocess
def cover(j):
    mat=[]
    for w in range(6):
        _,M,N=matrices(w,global_units=True)
        mat.append(M if j==0 else M[:56]+N[56:])
    diffs=[]
    while mat:
        diffs.append(mat[0])
        mat=[[[y-x for x,y in zip(r,s)] for r,s in zip(u,v)] for u,v in zip(mat,mat[1:])]
    with TemporaryDirectory(dir=os.environ.get('TMPDIR','.')) as tmp:
        path=Path(tmp)/'differences'
        save([row for m in diffs for row in m],path)
        prog=os.environ.get('CENTRAL_COVER','./end_checks/work/central-cover')
        v=pol(subprocess.check_output([prog,str(path)],text=True).strip())
    print('[X] projective central cover',j,'degree in w',v.deg()[0],flush=True)
    record('central-cover','w',form=j,polynomial=str(v))
    return v
if __name__=='__main__':
    fs=cover(0).gcd(cover(1)).factors()
    assert len(fs)==2 and all(not (a*(a-1)).rem(v) for v in fs)
    print('[X] common exceptional factors',[(str(v) if v.deg()[0]<5 else v.deg()[0]) for v in fs],flush=True)
