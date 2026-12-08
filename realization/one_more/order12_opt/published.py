"""Convert the coefficient files of the published methods of order 12 (NodePy, method_coefficients/rk1210.txt: Feagin, 25 stages; rk129hiroshi.txt: Ono, 29 stages)
to lines 'a i j value', 'b i value'.   usage: published.py FOLDER OUTFOLDER"""
import sys
for f, n in (('rk1210.txt', 'feagin12'), ('rk129hiroshi.txt', 'ono12')):
    sec = ''; a = []; b = []
    for l in open(sys.argv[1]+'/'+f):
        u = l.lower().replace(' ', ''); w = l.split()
        if 'a[k,j]' in u: sec = 'a'; continue
        if 'bhat[k]' in u: sec = 'c'; continue                    # embedded weights: not used
        if 'b[k]' in u: sec = 'b'; continue
        if 'c[k]' in u: sec = 'c'; continue
        if sec == 'b' and len(w) == 2 and w[0].isdigit(): b.append((int(w[0])+1, w[1]))
        elif sec == 'a' and len(w) == 3 and w[0].isdigit(): a.append((int(w[0])+1, int(w[1])+1, w[2]))
        elif w and sec: print('skipped (section %s): %s' % (sec, l.strip()[:70])) if sec != 'c' else None
    print(n, len(a), 'entries of A,', len(b), 'weights')
    with open(sys.argv[2]+'/%s.txt' % n, 'w') as o: o.writelines(['a %d %d %s\n' % x for x in a]+['b %d %s\n' % x for x in b])
