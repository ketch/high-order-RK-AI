"""Checker B controls: python3 controls.py HALVESDIR
testA and testP over Q (planted and random planes); testB on genuine type-B halves over F_q, built by the
first checker's halves.py (HALVESDIR holds halves.py and tmp/halves_<state>_<q>.json); the half is put at the
right end, the left data are the annihilators of its U_6(12) and U_7(12)."""
import sys, os, json, glob, collections, cypari2
pari = cypari2.Pari(); pari.allocatemem(64 * 10**6, 4 * 10**9, silent=True)
here = os.path.dirname(os.path.abspath(__file__))
pari('setrand(7)'); pari('read("%s")' % os.path.join(here, 'p4b.gp'))
pari('chkPX()'); pari('ctlA(50)'); pari('ctlP(10)')
hd = sys.argv[1]; sys.path.insert(0, hd); import halves as H
cnt = collections.Counter(); bad = []
for fn in sorted(glob.glob(os.path.join(hd, 'tmp', 'halves_*.json'))):
    for st, q, par, c, x, z, A, C in json.load(open(fn)):
        F = H.Fq(q); u6 = H.U(F, A, C, 6, 12); u7 = H.U(F, A, C, 7, 12)
        assert len(u6) == 2 and len(u7) == 5
        r = pari('ctlBone(%d, %s, %s)' % (q, u6, u7))
        v = str(r[0]); cnt[(st, v)] += 1
        if v == 'fails': bad.append((st, q, par, c, x, z))
for k in sorted(cnt): print('control testB:', k, cnt[k])
print('genuine type-B halves tested:', sum(cnt.values()), '; rejected by testB (fails):', len(bad), bad[:5])
