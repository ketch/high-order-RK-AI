"""Build the precise algebraic opening with the hidden choices in the archived tableau."""
import ast,json,re,sys
from pathlib import Path
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'cgpt/priority-work'))
import opening5 as op
if sys.argv[1]=='seed20':
    spec=(root/'cgpt/certify-17-20-23/build20.py').read_text()
    h,sw,od=ast.literal_eval(re.search(r'^opening=(.*)$',spec,re.M)[1])
    text=f"# hidden parameters {list(h)}, node order {''.join(od)} {sw}"
else:
    text=Path(sys.argv[1]).read_text()
hit=re.search(r'# hidden parameters (\[[^\n]*?\]), node order ([wp]{4}) (True|False)',text)
hidden,order,swap=hit.groups()
S=op.run(tuple(ast.literal_eval(hidden)),swap=='True',tuple(order))
def field(x):
    v=op.q(x)
    return [[str(c) for c in y.to_list()[::-1]] for y in (v.a,v.b)]
assert all(not (sum((a*z for a,z in zip(row,S.z)),op.q(0))-c*zi)
           for row,c,zi in zip(S.A,S.c,S.z))
Path(sys.argv[2]).write_text(json.dumps(dict(args=hit.groups(),A=[[field(x) for x in r] for r in S.A],
                      c=list(map(field,S.c)),z=list(map(field,S.z)),disc=field(op.E(op.disc)),
                      rows=[[o,list(map(field,f)),list(map(field,r))] for o,f,r in S.rows])))
