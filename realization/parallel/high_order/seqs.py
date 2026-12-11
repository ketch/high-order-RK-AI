"""Precompute the fewest-layer sequences (layersearch.py, fast modular mode) for a configuration and write them as JSON
for exact.py. Usage: python3 seqs.py OUT.json p n "gens=1,1;2,4" W"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import layersearch
out, p, n, g, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
gens = [tuple(map(int, x.split(','))) for x in g[5:].split(';')]
e = p - n - 2
cache = {}
for q, K in gens:
    if (q, K) == (1, 1):
        continue
    r = layersearch.search(q, K, W, False, seed=1, beam=30)
    cache['%d,%d,%d,0' % (q, K, W)] = r[2]
if e:
    r = layersearch.search(0, e, W, True, seed=1, beam=30)
    cache['0,%d,%d,1' % (e, W)] = r[2]
json.dump(cache, open(out, 'w'))
print(cache)
