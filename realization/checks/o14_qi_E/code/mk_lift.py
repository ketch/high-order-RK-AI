"""Write Singular scripts that produce mod-p cofactor certificates (generation only; the verification is
done by verify_modp.jl with Nemo, which never trusts these files).  Usage: python3 mk_lift.py PRIME OUTDIR"""
import sys
sys.path.insert(0, __import__("os").path.dirname(__file__))
from polyparse import parse, read_named

def show(P, names):
    terms = []
    for e, cf in sorted(P.items(), reverse=True):
        mon = "*".join(f"{n}^{k}" for n, k in zip(names, e) if k)
        s = str(cf) + ("*" + mon if mon else "")
        terms.append(s if s.startswith("-") else "+" + s)
    out = "".join(terms)
    return out[1:] if out.startswith("+") else out

def zchart(P):
    d = max(e[0] for e in P)
    return {(d - e[0], e[1], e[2]): cf for e, cf in P.items()}

def wmat(name, fname):
    # Singular's write() of a matrix writes only part of it; write every entry, row by row, comma-terminated
    return (f'link l_{name} = ":w {fname}"; int i_{name}; int j_{name};\n'
            f'for (i_{name} = 1; i_{name} <= nrows({name}); i_{name}++) {{ for (j_{name} = 1; j_{name} <= ncols({name}); j_{name}++) '
            f'{{ write(l_{name}, string({name}[i_{name}, j_{name}]) + ","); }} }}\nclose(l_{name});\n'
            f'print("{name}: " + string(nrows({name})) + " x " + string(ncols({name})));\n')

p, out = int(sys.argv[1]), sys.argv[2]
B = read_named("../in/b1_polys.txt")
W, D, E = B["W"], B["Ds"], B["Es"]
R1 = parse(open("../in/R1_Q.txt").read())
common = "option(redSB); option(redTail); short = 0;\n"
with open(f"{out}/lift_Y_{p}.sing", "w") as f:
    f.write(f"ring r = {p}, (Y,c,b), dp;\n{common}")
    for n, P in [("W", W), ("D", D), ("E", E), ("R1", R1)]:
        f.write(f"poly {n} = {show(P, ('Y','c','b'))};\n")
    f.write('ideal F = W, D, E, R1;\nideal G = std(F);\nprint("GB size " + string(size(G)) + ", vdim " + string(vdim(G)));\n')
    f.write("matrix T = lift(F, G);\n")
    f.write(f'write(":w lift_Y_{p}_G.txt", G);\n' + wmat("T", f"lift_Y_{p}_T.txt"))
    f.write('print("Singular self-check (0 = identity holds): " + string(size(module(matrix(F)*T - matrix(G)))));\nquit;\n')
with open(f"{out}/lift_Z_{p}.sing", "w") as f:
    f.write(f"ring r = {p}, (z,c,b), dp;\n{common}")
    for n, P in [("W", W), ("Dz", zchart(D)), ("Ez", zchart(E)), ("R1z", zchart(R1))]:
        f.write(f"poly {n} = {show(P, ('z','c','b'))};\n")
    f.write('ideal Fz = W, Dz, Ez, R1z, z^10;\nideal Gz = std(Fz);\nprint("z-chart N=10: GB size " + string(size(Gz)) + ", vdim " + string(vdim(Gz)));\n')
    f.write("matrix Tz = lift(Fz, Gz);\n")
    f.write(f'write(":w lift_Z_{p}_G.txt", Gz);\n' + wmat("Tz", f"lift_Z_{p}_T.txt"))
    f.write("ideal Fz11 = W, Dz, Ez, R1z, z^11;\nmatrix Tst = lift(Fz11, ideal(z^10));\n")
    f.write(wmat("Tst", f"lift_Z_{p}_stab.txt"))
    f.write('print("Singular self-check: " + string(size(module(matrix(Fz)*Tz - matrix(Gz)))) + " " + string(size(module(matrix(Fz11)*Tst - matrix(ideal(z^10))))));\nquit;\n')
print("written")
