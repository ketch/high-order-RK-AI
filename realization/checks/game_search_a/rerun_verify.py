"""Rerun game_search's own env.verify on the stored json results (checker A).
usage: python rerun_verify.py GAMESEARCH_DIR file.json ...
"""
import sys
import json
import numpy as np
sys.path.insert(0, sys.argv[1])
import env  # noqa: E402
from env import verify, P  # noqa: E402


class S:
    pass


for path in sys.argv[2:]:
    d = json.load(open(path))
    s = S()
    s.k = d["k"]
    s.A = np.array(d["A"], dtype=np.int64) % P
    s.c = [int(x) for x in d["nodes"]]
    s.eta = np.array(d["eta"], dtype=np.int64) % P
    s.n = len(s.c)
    assert d["P"] == P
    env._tables(s.k)   # INV, FACT tables used by Jpoly (normally set by State())
    r = verify(s)
    print(path, "k", s.k, "stages", s.n, "env.verify ->", r, "stored", d["verify"],
          "OK" if (r[0] == s.n and r[1] and r[2] and list(r) == d["verify"]) else "MISMATCH", flush=True)
