"""Which opening is inside which tableau (checker B of realization/certify29). [N], mpmath 60 digits.
The second part enters the joined tableau reversed, with physical nodes 1 - d c; its first 15 stages (the opening) are therefore the
last 15 stages of the 94-stage tableau, in reverse order. Prints max |c_(95-i) - (1 - d c'_i)| over the opening stages i = 1..15
for each pair (opening file, tableau file).   usage: python3 -B opening_nodes.py REPO"""
import sys, json, mpmath
from mpmath import mpf
mpmath.mp.dps = 60; R = sys.argv[1]+'/realization'
k = mpmath.findroot(lambda t: 216*t**5-738*t**4+723*t**3+72*t**2-346*t+48, mpf('0.1493'))
def qk(l): return mpmath.fsum(mpmath.mpf(mpmath.fraction(*map(int, c.split('/'))) if '/' in c else c)*k**i for i, c in enumerate(l))
def nodes(fn):
    O = json.load(open(fn)); sq = mpmath.sqrt(qk(O['disc'][0])); return [qk(t[0])+sq*qk(t[1]) for t in O['c']], O.get('swap')
def tab_nodes(fn):
    A = {}
    for line in open(fn):
        t = line.split()
        if t and t[0] == 'a': A.setdefault(int(t[1]), []).append(mpf(t[3]))
    s = max(A)+0; return [mpf(0)]+[mpmath.fsum(A[i]) for i in range(2, s+1)]
d = mpf(json.load(open(R+'/moderate/explicit12/data/P29E_fit_1.json'))['d'])
for of in ['opening29.json', 'opening29s.json']:
    c, sw = nodes(R+'/certify29/data/'+of)
    for tf in ['../search/solutions/s94_p29_certify29_c29.txt', '../search/solutions/s94_p29_certify29_c29s.txt', '../search/solutions/s94_p29_certify29_c29s.txt']:
        cc = tab_nodes(R+'/'+tf); n = len(cc)
        print('%-16s (swap %s) vs %-42s: max |node difference| over the 15 opening stages %s' % (of, sw, tf, mpmath.nstr(max(abs(cc[n-1-i]-(1-d*c[i])) for i in range(15)), 3)))
