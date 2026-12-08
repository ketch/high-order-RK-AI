"""Exact spanning-space test of the adjoint word identities."""
def verify(S, rows, rho, moments, degree, extra, Q):
    n = S.n
    sparse = [[(j,v) for j,v in enumerate(row) if v] for row in S.A]
    zero = Q(0)
    def matrix(v):
        return [sum((a*v[j] for j,a in row if v[j]),zero) for row in sparse]
    def diagonal(v):
        return [x*y for x,y in zip(S.c,v)]
    def dot(r,v):
        return sum((a*b for a,b in zip(r,v) if a and b),zero)
    moment_rows = [rho]
    for _ in range(extra):
        moment_rows.append(diagonal(moment_rows[-1]))
    # At degree k store a basis of (w(A,C)z, w(J,t)1 evaluated at 1).
    basis = [[*S.z,Q(1)]]
    widths = []
    for k in range(degree+2):
        widths.append(len(basis))
        for *v,g in basis:
            if k<=degree:
                for i,r in enumerate(rows):
                    assert not (dot(r,v)-(g if i==k else zero))
            for i,r in enumerate(moment_rows):
                if k<=degree or i<extra:
                    assert not (dot(r,v)-g*moments[k+i])
        if k==degree+1: break
        pivots = {}
        for *v,g in basis:
            for w in ([*matrix(v),g/(k+1)],[*diagonal(v),g]):
                for j in range(n+1):
                    if not w[j]: continue
                    if j not in pivots:
                        leading = w[j]
                        pivots[j] = [x/leading if x else zero for x in w]
                        break
                    c = w[j]
                    for l in range(j,n+1):
                        if pivots[j][l]: w[l] -= c*pivots[j][l]
        basis = list(pivots.values())
    print('Exact homogeneous word-space dimensions:', widths, flush=True)
