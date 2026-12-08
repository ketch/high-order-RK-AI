from pathlib import Path
import json,sys,os
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'priority-work'))
import opening5 as op
h=('1.228701','0.666692','0.488698','0.203919','0.621994')
other=os.environ.get('RK_CERT_ORDER')=='25'
if other: h=('0.209372','0.867385','0.482052','0.283003','0.510657')
s=op.run(h,other)
def val(x): return [[str(c) for c in v.to_list()[::-1]] for v in (op.q(x).a,op.q(x).b)]
obj=dict(args=list(h),A=[[val(t) for t in r] for r in s.A],c=[val(t) for t in s.c],z=[val(t) for t in s.z],rows=[[o,[val(t) for t in f],[val(t) for t in r]] for o,f,r in s.rows],disc=val(op.E(op.disc)))
(here/('opening25.json' if other else 'opening.json')).write_text(json.dumps(obj))
