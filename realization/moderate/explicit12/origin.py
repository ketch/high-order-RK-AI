"""python3 origin.py POOL.jsonl ZEROS.jsonl: for every zero of pop.jl the nearest points of the pools (distance in d, a, x_2..x_8 only, which have no arbitrary signs), in the order in which they were stored"""
import sys, json
P = [json.loads(l) for l in open(sys.argv[1])]; Z = [json.loads(l) for l in open(sys.argv[2])]
d = lambda u, v: max(abs(a-b) for a, b in zip(u[:9], v[:9]))
for j in sorted({p['j'] for p in P}): print('pool', j, 'points', sum(p['j'] == j for p in P), 'by process', {s: sum(p['j'] == j and p['s'] == s for p in P) for s in {p['s'] for p in P}})
T = [(i, p) for i, p in enumerate(P) if p['j'] == max(q['j'] for q in P)]
for i, p in T: print('line', i+1, 'process', p['s'], 'pool', p['j'], [round(x, 3) for x in p['v'][:9]])
for k, z in enumerate(Z):
    r = sorted((round(d(z['v'], p['v']), 3), i+1, p['j']) for i, p in enumerate(P)); print('zero', k+1, [round(x, 3) for x in z['v'][:9]], 'nearest (distance, line, pool)', r[:3], 'in the last pool', [a for a in r if a[2] == T[0][1]['j']][:2])
