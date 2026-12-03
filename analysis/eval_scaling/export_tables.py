"""Write instruction tables (same JSON format as search/structured_ns/data/table_s*_p*.json).
Usage: python3 export_tables.py s:p [s:p ...]   -> data/table_s{s}_p{p}.json"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
from rkfast import Evaluator  # noqa: E402
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
for arg in sys.argv[1:]:
    s, p = map(int, arg.split(":"))
    ev = Evaluator(s, p)
    T = ev.table
    d = dict(s=s, p=p, n=int(T.n), levels=[[v.tolist() for v in L] for L in T.levels],
             selected=T.selected.tolist(), gamma=[float(g) for g in ev.w])
    json.dump(d, open(os.path.join(HERE, "data", f"table_s{s}_p{p}.json"), "w"))
    print(arg, "entries", T.n, "trees", len(ev.trees))
