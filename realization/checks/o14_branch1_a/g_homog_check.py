"""g_homog_check.py: every element of G (G_homog_Q.txt = b1_homog_Ip_GB_mine3.txt) is homogeneous in
(Y,c,b,h) over Q (exponents only; the degree argument of step (1) needs <G> homogeneous)."""
import re
s = open('G_homog_Q.txt').read().strip()
assert '(' not in s
var_re = re.compile(r'([Ycbh])(?:\^(\d+))?')
bad = 0; degs = []
for i, p in enumerate(s.split(',')):
    ds = set()
    for t in re.findall(r'[+-]?[^+-]+', p):
        ds.add(sum(int(k) if k else 1 for v, k in var_re.findall(t)))
    if len(ds) != 1:
        bad += 1
    degs.append(max(ds))
print('elements', len(degs), '; non-homogeneous', bad, '; degrees from', min(degs), 'to', max(degs))
