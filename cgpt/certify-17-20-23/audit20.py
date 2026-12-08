"""Evaluate the independent nonlinear tree conditions on the predictor intervals."""
import sys
from adjoint23 import readblocks
from predict22_audit import trees, iv, b, F, ten

def audit(path):
    _, A, B, marks = readblocks(path)
    profiles, densities = {}, {}
    count = worst = 0
    for n in range(1, 10):
        profiles[n], densities[n] = [], []
        for forest in trees(n):
            phi, gamma = [iv(1)] * 22, n
            for k, j in forest:
                phi = [u*v for u, v in zip(phi, profiles[k][j])]
                gamma *= densities[k][j]
            stage = [b.dot(row, phi) for row in A]
            residuals = [b.dot(row, phi) - (F(n,gamma) if i == n-1 else 0)
                         for i, row in enumerate(B)]
            residuals.append(stage[13] - F(1,gamma))
            residuals.extend(stage[i] - b.pw(x,n)[-1]/gamma
                             for i, x in enumerate(marks, 19))
            assert all(v.has0() for v in residuals), (n, forest)
            worst = max(worst, *(v.mag() for v in residuals))
            profiles[n].append(stage)
            densities[n].append(gamma)
            count += 1
    assert count == 486
    print('All', count, 'trees, nine dense rows and four noninitial marks enclose their targets.')
    print('Maximum absolute residual upper bound:', ten(worst))

if __name__ == '__main__':
    audit(sys.argv[1])
