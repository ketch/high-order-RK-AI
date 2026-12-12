"""quadratic conditions of the three rows of order 8 for several seeds and nodes y6.   python3 tquad.py first.json"""
from first8s import *
import json, glob
mp.mp.dps=60; D=json.load(open(sys.argv[1])); q=[mpf(x) for x in D['q']]; s=mpf(D['s']); x=[mpf(t) for t in D['x']]; ST,df=stages8(q,s,x); print("defects",[mp.nstr(t,3) for t in df],"nodes",[mp.nstr(t[1],8) if t[1] is not None else None for t in ST])
for f in sorted('../../../search/solutions/'+n+'.txt' for n in ('s13_p9_quadstruct_m13fix34_seed100_56', 's13_p9_quadstruct_m13fix34_seed101_32', 's13_p9_quadstruct_minpack_seed1001_1101', 's13_p9_quadstruct_nsgeo_seed1001_402', 's13_p9_quadstruct_nsgeo_seed1001_720')):
    try: seed=load(f,13)
    except Exception as e: print(f,e); continue
    for k,y6 in enumerate(('0.15','0.6','1.2','-0.4')):
        try: S,_=build_first8(seed,ST,mpf(y6),verbose=(k==0 and f.endswith('0_j4.txt'))); print(f.split('_')[-2:],y6,[mp.nstr(t,6) for t in quad(S)])
        except (AssertionError,ValueError) as e: print(f,y6,repr(e)[:100]); break
