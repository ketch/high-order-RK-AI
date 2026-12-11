"""sweep_lemB.py LOG KIND: rerun h1_next Lemma B's conclusions (lemmaB.test) on every space of a sweep log (KIND x2 | x1)
that has a verified block of 4 + down stage; spaces regenerated with fam_t1 (unique modulo U, see CHECK.md)."""
import sys, json, random
from fractions import Fraction as Fr
import kx, fam_t1, lemmaB
log, kind = sys.argv[1], sys.argv[2]
rng = random.Random(1)
for l in open(log):
    r = json.loads(l)
    if not (r.get('block') and r['block']['ok']):
        continue
    p = r['par']
    W, U = (fam_t1.x2 if kind == 'x2' else fam_t1.x1)(p['r'], p['d'], Fr(p['lam']), rng)
    try:
        res = lemmaB.test(kx.Space(W), U)
    except Exception as ex:
        res = dict(error=repr(ex)[:200])
    print(json.dumps(dict(par=p, **res)), flush=True)
