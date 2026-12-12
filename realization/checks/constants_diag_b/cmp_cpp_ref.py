"""cmp_cpp_ref.py BIN S [SCEN...]: compare own_count (C++, reduced states) with ref_count.py (full states) for all g + h <= S
in the given scenarios (default: all)."""
import sys, subprocess
from ref_count import make, SCEN, ALL
BIN, S = sys.argv[1], int(sys.argv[2]); only = sys.argv[3:] or list(SCEN)
for sc, cp in SCEN.items():
    if sc not in only: continue
    out = subprocess.run([BIN, sc, str(S)], capture_output=True, text=True, check=True).stdout.split('\n')
    T = {(int(a), int(b)): int(c) for a, b, c in (l.split() for l in out if l.strip())}
    f = make(ALL, cp)
    bad = [(g, h, T[g, h], f(g, h)) for (g, h) in T if T[g, h] != f(g, h)]
    print(sc, 'pairs', len(T), 'differences', bad, 'N(8,8) =', T.get((8, 8)), flush=True)
