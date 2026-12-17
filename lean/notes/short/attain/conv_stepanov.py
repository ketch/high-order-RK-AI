# data/stepanov15_order10.txt -> spancheck tower layout. Rows: 9 integers = coefficients of the basis
# (1, r3, r7, r21, al, be, r7*al, r7*be) and a denominator (rkstruct.py read_file; Stepanov 2025, Sec. 5).
# Order of rows: c (s), b (s), strict lower A row by row. Tower: r3^2=3, r7^2=7, al^2=(7+2 r7)/21,
# r21 = r3*r7, be = r21*al*(7-2*r7)/21 (= sqrt(21)/(21 al) = beta at the real point).
import sys
from mpmath import mp, mpf, sqrt
src, dst = sys.argv[1], sys.argv[2]
s = 15
rows = [l.split() for l in open(src) if l.strip() and not l.startswith("#")]
assert all(len(r) == 9 for r in rows) and len(rows) == 2 * s + s * (s - 1) // 2, len(rows)
names = ["1", "r3", "r7", "r3*r7", "al", "(r3*r7*al*(7-2*r7)/21)", "r7*al", "r7*(r3*r7*al*(7-2*r7)/21)"]
def expr(r):
    num = [int(x) for x in r[:8]]; den = int(r[8]); assert den > 0
    terms = [f"({n}/{den})*{nm}" for n, nm in zip(num, names) if n != 0]
    return " + ".join(terms) if terms else "0"
mp.dps = 60
r3, r7 = sqrt(3), sqrt(7); al = sqrt((7 + 2 * r7) / 21); be = sqrt((7 - 2 * r7) / 21)
B = [mpf(1), r3, r7, r3 * r7, al, be, r7 * al, r7 * be]
beT = r3 * r7 * al * (7 - 2 * r7) / 21
assert abs(beT - be) < mpf(10) ** -50
val = lambda r: sum(int(x) * y for x, y in zip(r[:8], B)) / int(r[8])
c = rows[:s]; b = rows[s:2 * s]; Ar = rows[2 * s:]
out = ["# Stepanov 2025 (doi:10.5281/zenodo.15429897), 15 stages, order 10; from data/stepanov15_order10.txt",
       "var r3 r3^2 - 3", "var r7 r7^2 - 7", "var al al^2 - 1/3 - 2/21*r7"]
k = 0; A = [[mpf(0)] * s for _ in range(s)]
for i in range(s):
    for j in range(i):
        e = expr(Ar[k]); A[i][j] = val(Ar[k])
        if e != "0": out.append(f"a {i+1} {j+1} {e}")
        k += 1
for i in range(s):
    e = expr(b[i])
    if e != "0": out.append(f"b {i+1} {e}")
# c = A 1 check (numerical, 50 digits)
print("max |c - A1|:", max(abs(val(c[i]) - sum(A[i])) for i in range(s)))
open(dst, "x").write("\n".join(out) + "\n")
print("written", dst)
