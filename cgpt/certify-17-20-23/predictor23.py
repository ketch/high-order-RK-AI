"""Certify the branch-B predictor from line 2, retaining dyadic coefficient enclosures."""
import json
import sys
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'priority-work'))
from predict22 import certify
from predict22_audit import audit
from iv import iv

def encode(x):
    if isinstance(x, (list, tuple)):
        return list(map(encode, x))
    v = iv(x)
    return [v.a, v.b]

if __name__ == '__main__':
    blocks = certify(line=1)
    Path(sys.argv[1]).write_text(json.dumps(encode(blocks)))
    audit(*blocks)
