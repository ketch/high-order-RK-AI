"""Fill the cache: python3 compute.py structure NAME ... | ranks NAME ...   (names as in common.METHODS)

structure: discrete data of rkstruct.structure, for methods that are not in the cache of the drafts.
ranks: for m = 1..s the rank of the block of (A; b) with rows > m and columns <= m, with the program of the draft g09_ranks.py.
"""
import json
import sys
import time

import common
from common import METHODS, rkstruct

rkstruct.CACHE = common.HERE / "cache"
RANKS = common.HERE / "cache" / "ranks.json"

if __name__ == "__main__":
    for n in sys.argv[2:]:
        t = time.time()
        if sys.argv[1] == "structure":
            D = rkstruct.structure(n)
            print(n, D["stages"], [len(x) for x in D["F"]], [len(x) for x in D["Fh"]], f"{time.time() - t:.0f} s")
        else:
            from g09_ranks import profile
            T = json.loads(RANKS.read_text()) if RANKS.exists() else {}
            r, gap = profile(rkstruct.Method(n))
            T[n] = dict(file=METHODS[n][3], ranks=r, gap=f"{gap:.0e}")
            RANKS.write_text(json.dumps(T).replace('"}, ', '"},\n'))
            print(n, r, f"gap {gap:.0e}, {time.time() - t:.0f} s", flush=True)
