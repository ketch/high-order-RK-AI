"""Checker b: NOTES Section 2 'Not forced', last sentence: for u = [.], [[.]], [.,.] the relations
alpha(u o v) + alpha(v o u) = alpha(u) alpha(v) (o = Butcher product: graft the second tree onto the root of the first)
for all v with |u| + |v| <= p.  Prints, per file and per u, the number of v for which the relation holds / total."""
import glob, os, re
import mpmath as mp
import eob
mp.mp.dps = 60
def bp(u, v):
    return eob.canon(u + (v,))
us = [((),), ((((),),)), ((), ())]
us = [((),), (((),),), ((), ())]
for f in sorted(glob.glob('../../effective_order/methods/*.txt')):
    if 'cat' in f:
        continue
    name = os.path.basename(f)
    p = int(re.match(r's(\d+)_p(\d+)_', name).group(2))
    A, b, _ = eob.read_method(f, 60)
    al = eob.rk_char(A, b, p)
    out = []
    for u in us:
        vs = eob.all_trees(p - eob.order(u))
        held = sum(1 for v in vs if abs(al[bp(u, v)] + al[bp(v, u)] - al[u] * al[v]) < mp.mpf(10) ** -40)
        out.append("u=%s: %d/%d" % (u, held, len(vs)))
    print("%-36s %s" % (name, "  ".join(out)))
