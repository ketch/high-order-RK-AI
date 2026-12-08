"""Negative-real poles of the scalar stability functions of three stored decimal tableaux."""
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parents[1] / 'realization/moderate'
for name in ('dirk/methods/order19_37.txt', 'dirk2/methods/order19_37b.txt',
             'dirk2/methods/order20_41.txt'):
    A, b = {}, {}
    for line in (root / name).read_text().splitlines():
        w = line.split()
        if w[:1] == ['a']:
            A[int(w[1]), int(w[2])] = F(w[3])
        elif w[:1] == ['b']:
            b[int(w[1])] = F(w[2])
    n = max(i for i, j in A)
    d, i0 = min((A[i, i], i) for i in range(1,n+1) if A.get((i,i),0)<0)
    z = 1/d
    assert sum(A.get((i,i),0)==d for i in range(1,n+1))==1
    # Before the singular stage store values; from there on store residues.
    v = {}
    for i in range(1,n+1):
        if i <= i0:
            num = 1+z*sum(A.get((i,j),0)*v[j] for j in range(1,i))
            v[i] = -num/d if i==i0 else num/(1-z*A.get((i,i),0))
        else:
            v[i] = z*sum(A.get((i,j),0)*v[j] for j in range(i0,i))/(1-z*A.get((i,i),0))
    residue = z*sum(b.get(i,0)*v[i] for i in range(i0,n+1))
    assert residue
    print(Path(name).stem, 'stage', i0, 'pole', float(z), 'residue', float(residue))
