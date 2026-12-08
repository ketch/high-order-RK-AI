"""Export the exact Zhang predictor in the project’s degree-eight number field."""
from pathlib import Path
import os,sys,json
from fractions import Fraction
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'cgpt/order21'))
from exact import configure,Q
src=root/'realization/moderate/explicit2'
sys.path.insert(0,str(src))
import build20 as m
os.chdir(src);configure(m)
ratios=list(map(Fraction,sys.argv[2:]))
ys=[Q(r.numerator)/Q(r.denominator) for r in ratios]
S,st=m.build_first9(ys,list(map(Q,[2,3,4])))
B=m.test_first(S,9,st)
encode=lambda t:list(map(str,t.coefficients())) if t else []
Path(sys.argv[1]).write_text(json.dumps([[[encode(v) for v in r] for r in M] for M in [S.A,B]]))
