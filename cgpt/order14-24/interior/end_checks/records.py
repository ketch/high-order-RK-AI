"""Archive exact factors, with their defining chart and coordinate."""
import json
import os
from pathlib import Path
def record(family,coordinate,**data):
    target=os.environ.get('END_FACTOR_DIR')
    if not target:return
    path=Path(target)/(family+'.jsonl')
    with path.open('a') as stream:
        stream.write(json.dumps(dict(coordinate=coordinate,**data),sort_keys=True)+'\n')
