"""Regenerate the seed prover's predictor with its archived choice of eleven columns."""
import json,sys
from pathlib import Path
root=Path(__file__).resolve().parents[2]
work=Path(sys.argv[1]).resolve(); checks=root/'realization/checks/orders20_23_exact'
d=root/'realization/moderate/explicit20b/data'
source=checks/'pred20.py'
sys.path.insert(0,str(checks))
ids=work/'ids20.json'
ids.write_text(json.dumps({'ids':[7,8,15,10,12,11,4,3,16,6,13]}))
sys.argv=list(map(str,[source,work/'joint20.pkl',d/'s20_47_e2_1.first.json',d/'s20_47_e2_1.json',
    d/'s20_47_e2_B.seed',root/'cgpt/certify-17-20-23/gauges20.json',work/'pred20.pkl',4000,ids]))
code=source.read_text().split('    if len(sys.argv) > 8:\n        adj, L, Bj, mj =')[0]
exec(compile(code,str(source),'exec'),{'__file__':str(source),'__name__':'__main__'})
