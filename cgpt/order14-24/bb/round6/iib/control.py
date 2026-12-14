"""Plant known actual simple places in a vector rational function as an end-to-end control."""
from fit import fit,replay,np,Path
import sys
from tempfile import TemporaryDirectory
pts=[list(map(int,line.split())) for line in Path(__file__).with_name('places.txt').read_text().splitlines()]
p=1009
assert all(v[0]==p for v in pts)
rows=[]
for k in range(600,800):
    y=[sum(pow(k-v[1],-1,p)*(v[j] if j>1 else 1) for v in pts)%p for j in range(1,5)]
    rows.append([k]+y+[0]*4)
with TemporaryDirectory() as w:
    out=fit(np.array(rows,dtype=np.uint64).T.copy(),p,Path(w)/'control.json')
    assert len(out['modulus'])==len(pts)+1
    replay(out)
    out['base'][0][0]=(out['base'][0][0]+1)%p
    try:replay(out)
    except (AssertionError,ZeroDivisionError,ValueError):
        print('perturbed X correctly rejected')
    else:raise AssertionError('false input accepted')
