"""Export the regular curve and its primitive seven signed scale coefficients."""
import json, os, sys
from pathlib import Path
base = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(base), str(base/'end_checks'), str(base.parent)]
from algebra import pol, prim, cof, qcols
from partner import K

def export(path):
    regular = json.loads((base/'end_checks/remaining.json').read_text())['regular']
    curve = pol(regular['curve'])
    shape = list(map(pol, regular['shape']))
    normal, content = prim(cof(qcols(shape)))
    assert not (content-pol('a^2'))
    coeff = [m*k for m,k in zip(normal,K)]
    path.write_text('\n'.join(map(str,[curve]+coeff))+'\n')
    print('[X] regular curve and primitive scale coefficients',curve.deg(),[v.deg() for v in coeff])

if __name__ == '__main__':
    export(Path(sys.argv[1]))
