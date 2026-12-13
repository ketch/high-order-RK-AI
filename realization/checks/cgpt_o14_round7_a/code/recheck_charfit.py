"""Independent recheck [M] of the input quoted in degree.md: the sampled monic characteristic polynomials of tau
(pilot 2, files char-P-*.txt, one line per accepted fibre: k0 then the 325 coefficients of Y^0..Y^324) are
projectively proportional to the fitted array A (char-P.npy, 325 x 14758, ascending powers of k) at every sample,
and the sampled k0 are distinct.  Cross-multiplication with the top row: A_i(k0) * chi_324 == A_324(k0) * chi_i,
together with A(k0, .) != 0 (chi is monic, so proportionality also needs A_324(k0) != 0).
Usage: python3 recheck_charfit.py P ARRAY.npy SAMPLE_FILES..."""
import sys
import numpy as np
p = int(sys.argv[1])
A = np.load(sys.argv[2], allow_pickle=False).astype(np.int64)
assert A.shape == (325, 14758) and A.max() < p
rows = []
for f in sys.argv[3:]:
    a = np.fromfile(f, sep=' ', dtype=np.int64)
    assert a.size % 326 == 0
    rows.append(a.reshape(-1, 326))
S = np.concatenate(rows)
k0 = S[:, 0]
chi = S[:, 1:]
assert np.all(chi[:, -1] == 1) and chi.max() < p and k0.max() < p
n = len(k0)
print('samples', n, 'distinct k0', len(np.unique(k0)))
assert len(np.unique(k0)) == n
# Horner evaluation of all 325 rows at all sample points, vectorized over points.
vals = np.zeros((325, n), dtype=np.int64)
for i in range(325):
    v = np.zeros(n, dtype=np.int64)
    row = A[i]
    for c in row[::-1]:
        v = (v * k0 + c) % p
    vals[i] = v
top = vals[324]
bad_top = int(np.sum(top == 0))
lhs = (vals * chi[:, 324][None, :]) % p          # chi_324 = 1
rhs = (top[None, :] * chi.T) % p
mism = np.sum(lhs != rhs, axis=0)
print('fibres with A_324(k0) = 0:', bad_top)
print('fibres with some coefficient not proportional:', int(np.sum(mism > 0)))
print('fibres passing all 325 cross products with A_324(k0) != 0:', int(np.sum((mism == 0) & (top != 0))))
# negative control: perturb one sampled coefficient
chi2 = chi.copy(); chi2[5, 100] = (chi2[5, 100] + 1) % p
print('negative control rejected:', bool((vals[100, 5] * 1 - top[5] * chi2[5, 100]) % p != 0))
