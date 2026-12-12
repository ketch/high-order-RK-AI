"""Rerun the published project certificate and transfer its full precision boxes."""
from pathlib import Path
from fractions import Fraction as F
import sys,runpy,tempfile,json
root=Path(__file__).resolve().parents[2]
source=root/'realization/one_more/order12_opt'
dest=Path(sys.argv[1])
A=[[F(0)]*19 for _ in range(19)]
for line in (source/'../../../search/solutions/s19_p12_realization_smallcoef.txt').read_text().splitlines():
    v=line.split()
    if v[0]=='a':A[int(v[1])-1][int(v[2])-1]=F(v[3])
c=list(map(sum,A));d=1-c[14]
with tempfile.TemporaryDirectory() as tmp:
    sys.argv=[str(source/'refine.py'),str(Path(tmp)/'coeff.txt'),'93/250','427/1000','191/500',*map(str,[c[3],c[5],*c[7:10],(1-c[16])/d,1-c[13]])]
    ns=runpy.run_path(sys.argv[0])
def enc(x):return [x.m-x.r,x.m+x.r]
assert ns['P']==1600
dest.write_text(json.dumps([[[enc(x) for x in r] for r in ns['At']],[enc(x) for x in ns['bt']]]))
