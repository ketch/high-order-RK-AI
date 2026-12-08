#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B planes.py 3 4 5 6 7 8 9 10 > planes.log
python3 -B count.py > count.log
python3 -B - <<'PY'
from pathlib import Path
P=Path('planes.log').read_text().splitlines()
assert len(P)==36 and sum(s.endswith(' excluded') for s in P)==28 and sum(s.endswith(' nonregular') for s in P)==8
T={int(v[0]):tuple(map(int,v[1:])) for l in Path('count.log').read_text().splitlines()[2:] if (v:=l.split())}
assert list(T)==list(range(1,101))
assert [T[p][-1] for p in range(22,31)]==[47,51,53,56,59,63,65,68,71]
assert T[100]==(328,332,334)
PY
