"""Own killable examples (x = 2b - 2): chain spaces (h1_b/lemi.chain_space) at new rational nodes, kept if the exact closure
(xclos) is full.  Writes ex_own/*.txt.  usage: python3 -B own_kills.py"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'h1_b'))
from lemi import chain_space
import xclos
rng = random.Random(11)
cfgs = [(6, [(2, 2, 0), (5, 2, 0)]), (6, [(1, 2, 0), (-2, 2, 0)]), (8, [(2, 2, 1), (5, 2, 1)]), (8, [(-1, 2, 1), (4, 2, 1)]),
        (9, [(1, 2, 0), (2, 2, 0), (5, 2, 0)]), (9, [(2, 2, 0), (-3, 2, 0), (4, 2, 0)]), (12, [(1, 2, 1), (2, 2, 1), (5, 2, 1)]),
        (7, [(2, 2, 1), (5, 2, 1)]), (10, [(2, 2, 2), (5, 2, 2)]), (4, [(2, 2, 1)]), (3, [(5, 2, 0)])]
for k, ch in cfgs:
    W = chain_space(k, ch)
    res, S, Sb = xclos.analyze(W, rng)
    full = res['closure'] == res['x'] + res['b']
    print('k=%d chains=%s x=%d b=%d mono=%d levels=%s closure=%d/%d %s' % (k, ch, res['x'], res['b'], res['mono'], res['dims'],
          res['closure'], res['x'] + res['b'], 'KILLABLE' if full else ''), flush=True)
    if full:
        fn = 'ex_own/kill_k%d_%s.txt' % (k, '_'.join('%d.%d.%d' % c for c in ch))
        json.dump([[int(a) for a in w] for w in W], open(fn, 'w'))
