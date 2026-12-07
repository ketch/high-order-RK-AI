"""Joined DIRK methods of ../../dirk/upper (their code builds A, b modulo a prime; everything else is computed here with lib.py from the definitions).   python3 test_joined.py PMAX"""
import sys, os
sys.dont_write_bytecode = True; U = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../dirk/upper'); sys.path.insert(0, U)
import json, random, numpy as np
import lib, mbuild as B
PM = int(sys.argv[1]); P = B.P; best = {}
def test(name, A, b, p): A = [[int(x) % P for x in r] for r in A]; lib.check(name, A, [sum(r) % P for r in A], [int(x) % P for x in b], p, P, exact=False)
for l in open(os.path.join(U, 'mseq.jsonl')):
    r = json.loads(l)
    if r[0] not in best or r[1] < best[r[0]][1]: best[r[0]] = r
for p, r in sorted(best.items()):
    if p <= PM: (A, b), sd = B.build_matched(r); test('matched join', A, b, p)
T = B.sequences()
for p in range(4, PM+1):
    e2 = (p-2)//2; e1 = p-2-e2; f = lambda e, sd: B.linear_system(e, T[0, e]['seq'], sd).matrix() if e else np.zeros((1, 1), dtype=B.DT)
    def g(sd): h1, h2 = random.Random(sd).randrange(1, P), random.Random(sd+7777).randrange(1, P); return B.join(f(e1, sd)*h1 % P, f(e2, sd+500)*h2 % P, p)
    (A, b), sd = B.attempt(g); test('join', A, b, p)
print('all assertions hold')
