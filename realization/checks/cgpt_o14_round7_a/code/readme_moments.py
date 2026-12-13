"""The moment formula of the round-7 README ('For reproduction ...'), in mpmath / sympy-compatible arithmetic."""
def moments(k, X):
    q = k * k * (6 * k * k - 15 * k + 10)
    F = [None] + [(k ** (j - 1) - q) / (k - 1) for j in range(1, 6)]
    a = [None, 1]; b = [None, 0]
    for j in range(1, 6):
        a.append(X * a[j]); b.append(X * b[j] + F[j])
    L = lambda n: 4 * n[6] - (9 + 6 * k) * n[5] + (5 + 15 * k) * n[4] - 10 * k * n[3]
    LA, LB = L(a), L(b)
    return [None] + [a[j] * LB - b[j] * LA for j in range(1, 7)]
THETA = [54, -675, 3300, -7425, 7722, -3003]   # theta = sum THETA[j-1] n_j (README)
