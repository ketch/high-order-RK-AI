import sys, json, random
import xclos, pclos
for fn in sys.argv[2:]:
    W = json.load(open(fn)); S = xclos.Space(W)
    for p in map(int, sys.argv[1].split(',')):
        print(fn.split('/')[-1], p, pclos.closure_p(S, p))
