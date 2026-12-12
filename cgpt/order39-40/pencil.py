"""Isolate the prescribed real zero of each adjoint multiplication pencil."""
from seed import R, mid, blow, chk, dot, J, jac, real, solve1
import numpy as np

# Each rational decimal is the center of an isolating interval of radius 1e-19.
# The index of the list is the pencil size minus one.
CENTERS = {
    18: """0.4250552096577118729031475 0.01032009714255543700366807
           0.6352621127533697049920762 0.5913395853053412020536883
           0.3195876227832645085443599 0.04050463524693227116881718
           0.06512174544212715613355240""".split(),
    19: """89.38663881628796162634909 0.2189160757140184800055179
           0.1840246276904029860630667 0.2710238774772216327361513
           0.4464402068978754647978289 0.1827197128724782384133125
           0.0003811501207697699050823399 0.5816846816350472964800526""".split(),
}

def determinant(matrix):
    matrix = [list(row) for row in matrix]
    result = R(1)
    for j in range(len(matrix)):
        i = max(range(j,len(matrix)),key=lambda r:abs(real(matrix[r][j])))
        if i != j:
            matrix[i],matrix[j] = matrix[j],matrix[i]
            result = -result
        pivot = matrix[j][j]
        result = result*pivot
        for i in range(j+1,len(matrix)):
            ratio = matrix[i][j]/pivot
            for l in range(j+1,len(matrix)):
                matrix[i][l] = matrix[i][l]-ratio*matrix[j][l]
    return result

def choose(system,degree,options,index,kernel,lincomb,piv,select):
    U = system.U(degree-1)
    n = len(U)
    N = kernel([[dot(J(u),f) for f in options] for u in U],len(options))
    assert len(N)==n==index
    G = [lincomb(w,options) for w in N]
    L = [[dot([R(0)]+u,f) for f in G] for u in U]
    T = [[dot(u+[R(0)],f) for f in G] for u in U]
    def matrix(x):
        return [[a-x*b for a,b in zip(l,t)] for l,t in zip(L,T)]
    def residual(q):
        return [determinant(matrix(q[0]))]

    center = R(CENTERS[degree][n-1])
    coarse = blow(center,R('1e-19')+center.rad())
    _,derivative = jac(residual,[coarse])
    chk(derivative[0][0])
    x = mid(center)
    for _ in range(6):
        f,D = jac(residual,[x])
        x = mid(x-f[0]/D[0][0])
    box = blow(x,R('1e-600'))
    _,D = jac(residual,[box])
    image = x-residual([x])[0]/D[0][0]
    assert image.inside(box) and abs(image-center)<R('1e-19')
    x = image
    for c in system.c:
        chk(x-c)

    M = matrix(x)
    def guess_col():
        _,_,vh = np.linalg.svd(np.array([[real(t) for t in row] for row in M]))
        return [int(np.argmax(np.abs(vh[-1])))]
    col, = select(guess_col)
    cols = [j for j in range(n) if j!=col]
    rows = piv([[r[j] for j in cols] for r in M],n-1) if n>1 else []
    v = solve1([[M[i][j] for j in cols] for i in rows],[-M[i][col] for i in rows]) if rows else []
    v.insert(col,R(1))
    w = lincomb(v,N)
    chk(w[index])
    print('Pencil size, isolating center (radius 1e-19):',n,CENTERS[degree][n-1],flush=True)
    return x,lincomb([u/w[index] for u in w],options)
