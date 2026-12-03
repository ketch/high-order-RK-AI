"""(5,5) moment classification by zero pattern. For each Z, a proper subset of {1,2,3,4}, write pat_Z.ms:
the omega-free word constraints of G(omega;5,5) (see gen_moments55.py), M_k - sum b_i c_i^k = 0,
M_k = 0 for k in Z, and z * prod_{k not in Z} M_k - 1 = 0. Variables are ordered z, a_ij, b_i, M1..M4, so
msolve -e 15 gives the elimination ideal in M1..M4: the relations satisfied by attainable moment vectors
with exactly the zero pattern Z (modulo a prime). [1] means the pattern does not occur."""
import itertools, sympy as sp, sys
exec(open("gen_moments55.py").read().split("z = sp.Symbol('z')")[0].split('"""', 2)[2])   # cons, m, a, b
z = sp.Symbol('z'); M = sp.symbols('M1:5')
vars_ = [z] + list(a.values()) + b + list(M)
prime = 1073741827
for r in range(0, 4):
    for Z in itertools.combinations(range(1, 5), r):
        eqs = [e for e in cons if e != 0] + [sp.expand(M[k] - m[k]) for k in range(4)]
        eqs += [M[k - 1] for k in Z]
        eqs.append(sp.expand(z * sp.Mul(*[M[k - 1] for k in range(1, 5) if k not in Z]) - 1))
        txt = ",".join(map(str, vars_)) + "\n" + str(prime) + "\n" + ",\n".join(str(e).replace("**", "^") for e in eqs) + "\n"
        assert "(" not in txt and ")" not in txt
        name = "pat_" + ("".join(map(str, Z)) or "none")
        open(name + ".ms", "w").write(txt)
        print(name, file=sys.stderr)
