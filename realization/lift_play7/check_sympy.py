"""Second independent exact check over Q, with the sympy engine of ../relaxed_games/exact.py (function replay: distinct
nodes, nu kills W_x(H), nu cuts U_H, interval of levels, closure, U_k = 0), plus slack at the special stages.
usage: python3 check_sympy.py plays.json key    (exact.py copied next to this file)"""
import sys, json
from sympy import QQ
from exact import replay
Z = json.load(open(sys.argv[1]))
key = sys.argv[2]
moves = [(QQ.from_sympy(__import__('sympy').Rational(x)), H, [QQ.from_sympy(__import__('sympy').Rational(c)) for c in nu])
         for x, H, nu in Z['results'][0][key]]
k = moves[0][1]
d, info = replay(k, QQ, moves)
for i, (H, L, sl, gen) in enumerate(info):
    print('stage %2d: order %d, cut [%s,%d], slack at the node %s, slack at the node 104729/31: %s' % (i + 1, H, L, H, sl, gen))
print('sympy replay passed: d =', d)
