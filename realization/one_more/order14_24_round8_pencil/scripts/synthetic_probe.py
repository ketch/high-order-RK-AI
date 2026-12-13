"""Positive/negative controls for height.py probe at full size (ours).

usage: python3 synthetic_probe.py OUTDIR NUMBITS DENBITS PROBEFILE...
Copies each real probe line (prime and the 324 leading positions) but replaces the 24 probe residues by the
residues of 24 fixed random fractions u/v with |u| of NUMBITS bits and v of DENBITS bits (seed 1), so that
height.py probe on OUTDIR/probe-* has a known answer."""
import os, random, sys
from math import gcd
out, nb, db = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
os.makedirs(out, exist_ok=True)
rnd = random.Random(1)
fr = []
while len(fr) < 24:
    u = rnd.getrandbits(nb) | (1 << (nb - 1)); v = rnd.getrandbits(db) | (1 << (db - 1))
    if gcd(u, v) == 1:
        fr.append((u if rnd.random() < 0.5 else -u, v))
for f in sys.argv[4:]:
    t = list(map(int, open(f).read().split()))
    p = t[0]
    res = [u * pow(v, -1, p) % p for u, v in fr]
    with open(os.path.join(out, os.path.basename(f)), "w") as g:
        print(*t[:325], *res, file=g)
