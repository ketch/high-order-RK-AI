"""Sample free functional coordinates from the published predictor builder."""
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
src=here.parents[1]/'realization/moderate/explicit20b'
sys.path.insert(0,str(src))
from first8s import stages8,mp,mpf
mp.mp.dps=110
D=json.loads((src/'data/s20_47_e2_1.first.json').read_text())
st,_=stages8(list(map(mpf,D['q'])),mpf(D['s']),list(map(mpf,D['x'])))
print(json.dumps([[mp.nstr(v,95) for v in f] for o,x,f in st]))
