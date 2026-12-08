"""nodes, weights, valuations of the stage errors (all trees through order N) of a stored method.   python3 info.py FILE STAGES N"""
import sys; sys.dont_write_bytecode = True
from real import *
def load(f, n):
    A = [[mpf(0)]*i for i in range(n)]; b = [mpf(0)]*n
    for l in open(f):
        w = l.split()
        if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
        elif w and w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
    return A, b
if __name__ == '__main__':
    mp.mp.dps = 110; A, b = load(sys.argv[1], int(sys.argv[2])); c = [mp.fsum(r) for r in A]; A = [list(r) for r in A]; v = stage_errors(A, int(sys.argv[3]))
    for i in range(len(b)): print(i+1, mp.nstr(c[i], 12), mp.nstr(b[i], 6), "v =", v[i])
