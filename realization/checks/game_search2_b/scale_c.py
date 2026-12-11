"""t -> alpha t for a stored one-end system modulo P: A -> alpha A, nodes -> alpha nodes, eta unchanged.
usage: python scale_c.py in.json out.json alpha
(Checker B's own version of game_search2/scale.py; verify_c.py is run on the output to confirm admissibility.)"""
import json, sys
P = 2147483579
d = json.load(open(sys.argv[1]))
al = int(sys.argv[3]) % P
assert al != 0
d['A'] = [[int(v) * al % P for v in r] for r in d['A']]
d['nodes'] = [int(v) * al % P for v in d['nodes']]
d['scaled_by_checker'] = al
json.dump(d, open(sys.argv[2], 'x'))
