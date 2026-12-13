import json, sys
from fractions import Fraction as F
d = json.load(open(sys.argv[1]))
outdir = sys.argv[2]
for t in d['tableaux']:
    A = [[F(x) for x in row] for row in t['A']]
    b = [F(x) for x in t['b']]
    c = [F(x) for x in t['c']]
    s = len(b)
    assert all(A[i][j] == 0 for i in range(s) for j in range(s) if j >= i), "not strictly lower"
    rs = [sum(A[i]) for i in range(s)]
    print(t['name'], 's =', s, 'c == A1:', rs == c, 'b2 =', b[1], 'c2 =', c[1], 'c9 =', c[-1], 'b9 =', b[-1])
    # D(1) defects
    d1 = [sum(b[i]*A[i][j] for i in range(s)) - b[j]*(1-c[j]) for j in range(s)]
    print('   D(1) defects all zero:', all(x == 0 for x in d1))
    y = [sum(A[i][j]*c[j] for j in range(s)) - c[i]**2/2 for i in range(s)]
    print('   y zero at stages:', [i+1 for i in range(s) if y[i] == 0])
    print('   max|a|:', float(max(abs(x) for r in A for x in r)), 'nodes:', [str(x) for x in c])
    with open(f"{outdir}/{t['name']}.txt", 'w') as f:
        f.write(f"# {t['name']} from github.com/Shonanu/rk79-structure examples/tableaux.json (exact rationals)\n")
        for i in range(s):
            for j in range(i):
                if A[i][j] != 0:
                    f.write(f"a {i+1} {j+1} {A[i][j]}\n")
        for i in range(s):
            f.write(f"b {i+1} {b[i]}\n")
