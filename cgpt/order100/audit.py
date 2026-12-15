"""Independent Taylor-series test of a one-based ordinary tableau over F_1000003."""
from pathlib import Path
import sys
import numpy as np

P = 1000003
DEGREE = 101

def load(path):
    lines = [line.split() for line in Path(path).read_text().splitlines() if line and line[0] != "#"]
    size = sum(line[0] == "b" for line in lines)
    A = np.zeros((size, size), dtype=np.int64)
    b = np.zeros(size, dtype=np.int64)
    for key, *data in lines:
        if key == "a":
            i, j, w = map(int, data)
            assert 1 <= j < i <= size
            A[i-1,j-1] = w
        else:
            i, w = map(int, data)
            b[i-1] = w
    return A,b

def rhs(y,coeff):
    x,z = y
    products = [np.convolve(a,b)[:len(x)] % P for a,b in [(x,x),(x,z),(z,z)]]
    v = np.vstack([x,z,*products])
    f = coeff[:,1:] @ v
    f[:,0] += coeff[:,0]
    return f % P

def audit(A,b,seed):
    rng = np.random.default_rng(seed)
    coeff = rng.integers(1,P,(2,6))
    y0 = rng.integers(1,P,2)
    exact = np.zeros((2,DEGREE+1),dtype=np.int64)
    exact[:,0] = y0
    for k in range(1,DEGREE+1):
        exact[:,k] = rhs(exact[:,:k],coeff)[:,-1] * pow(k,-1,P) % P
    fields = np.zeros((len(b),2,DEGREE),dtype=np.int64)
    flat = fields.reshape(len(b),-1)
    for i in range(len(b)):
        stage = np.zeros((2,DEGREE),dtype=np.int64)
        stage[:,0] = y0
        stage[:,1:] = ((A[i,:i] @ flat[:i]) % P).reshape(2,DEGREE)[:,:-1]
        fields[i] = rhs(stage,coeff)
    defect = ((b @ flat).reshape(2,DEGREE)-exact[:,1:]) % P
    bad = np.flatnonzero(defect.any(axis=0))
    return 1+bad[0],defect[:,bad[0]].tolist()

if __name__ == "__main__":
    A,b = load(sys.argv[1])
    for seed in (17,43,101):
        degree,errors = audit(A,b,seed)
        assert degree == DEGREE
        print(f"Quadratic system {seed}, first defect at degree {degree}, residues {errors}")
    A[-1,0] += 1
    A[-1,1] -= 1
    degree,_ = audit(A,b,17)
    assert degree < 100
    print(f"Row-sum-preserving control, first defect at degree {degree}")
