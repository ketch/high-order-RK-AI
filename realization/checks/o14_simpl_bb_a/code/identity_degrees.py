"""Degrees read from an identity file tau*U = H*C_b (gzip text: line 1 = coefficients of H in
ascending powers of a; line j+2 = coefficients of U_j(a), the coefficient of b^j)."""
import gzip, sys
def lastnz(tok):
    k = len(tok) - 1
    while k >= 0 and tok[k].lstrip('-') in ('0', '0/1'):
        k -= 1
    return k
fn = sys.argv[1]
degH = None; degaU = -1; degbU = -1; nrows = 0; lens = set()
with gzip.open(fn, 'rt') as fh:
    for i, line in enumerate(fh):
        tok = line.split()
        if i == 0:
            degH = lastnz(tok); lenH = len(tok)
            continue
        nrows += 1; lens.add(len(tok))
        k = lastnz(tok)
        if k >= 0:
            degaU = max(degaU, k); degbU = i - 1
print(f'{fn}: H has {lenH} entries, deg H = {degH}; U has {nrows} rows of lengths {sorted(lens)}; '
      f'deg_a U = {degaU}; deg_b U = {degbU}')
