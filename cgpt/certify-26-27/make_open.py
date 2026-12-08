from pathlib import Path
import json,sys,os
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'priority-work'))
import opening5 as op
order=int(os.environ['RK_CERT_ORDER'])
h={26:('1.281388','0.258005','0.055469','0.730051','0.596434'),27:('1.208933','0.915763','0.424258','0.178537','-0.18728')}[order]
s=op.run(h,False)
def val(x): return [[str(c) for c in v.to_list()[::-1]] for v in (op.q(x).a,op.q(x).b)]
obj=dict(args=list(h),A=[[val(t) for t in r] for r in s.A],c=[val(t) for t in s.c],z=[val(t) for t in s.z],rows=[[o,[val(t) for t in f],[val(t) for t in r]] for o,f,r in s.rows],disc=val(op.E(op.disc)))
(here/f'opening{order}.json').write_text(json.dumps(obj))
