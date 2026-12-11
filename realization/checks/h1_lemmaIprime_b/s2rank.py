"""dim S_2 and rank of S_2 on W (exact) for given example files.  usage: python3 -B s2rank.py FILES"""
import sys, json, random, xclos
for fn in sys.argv[1:]:
    out, S, Sb = xclos.analyze(json.load(open(fn)), random.Random(2))
    S2 = out['levels_bases'][1]
    print(fn.split('/')[-1], 'x=%d b=%d dim S_2=%d rank of S_2 on W=%d' % (S.x, S.b, len(S2), xclos.rank([S.R(v) for v in S2])))
