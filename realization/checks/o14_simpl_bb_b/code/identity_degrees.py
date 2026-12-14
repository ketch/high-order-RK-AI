"""Degrees of H and of the U rows in the reconstructed identity files (check B, own code).

Layout (round5.md): line 1 = coefficients of H(a), ascending; the next lines = coefficients of
U_j(a) for j = 0, 1, ..., ascending in a.  Reports per line: number of entries, index of the last
nonzero entry (= degree), and whether any entry is a fraction.  Also SHA-256 of the file.
Usage: python3 identity_degrees.py FILE
"""
import hashlib
import sys

path = sys.argv[1]
h = hashlib.sha256()
rows = []
with open(path, 'rb') as fh:
    for raw in fh:
        h.update(raw)
        toks = raw.split()
        last = -1
        frac = False
        for i, tk in enumerate(toks):
            if b'/' in tk:
                frac = True
            num = tk.split(b'/')[0]
            if num.strip(b'-+0') != b'':
                last = i
        rows.append((len(toks), last, frac))
print('file', path)
print('sha256', h.hexdigest())
print('lines', len(rows))
print('H: entries', rows[0][0], 'degree', rows[0][1], 'fractions', rows[0][2])
U = rows[1:]
print('U rows:', len(U), '; entries per row', sorted(set(r[0] for r in U)),
      '; max degree over rows', max(r[1] for r in U),
      '; rows with a nonzero entry', sum(1 for r in U if r[1] >= 0),
      '; highest row index with a nonzero entry', max(i for i, r in enumerate(U) if r[1] >= 0),
      '; any fraction', any(r[2] for r in U))
print('U row degrees:', [r[1] for r in U])
