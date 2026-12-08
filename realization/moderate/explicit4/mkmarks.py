"""python3 mkmarks.py OUT FIRST.json[:which] ...: writes the normalized marks (line "K m1 .. mw") for sp.jl"""
import sys, json
with open(sys.argv[1], 'x') as f:
    for a in sys.argv[2:]:
        fn, _, wh = a.partition(':'); D = json.load(open(fn)); w = D.get('w', 4); m = D['marks'][:w-1]+[D['marks'][w-1+int(wh or 0)]]; f.write(" ".join([str(D['K'])]+["%.17g" % float(x) for x in m])+"\n")
