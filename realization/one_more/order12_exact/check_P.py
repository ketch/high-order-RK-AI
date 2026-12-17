import sys
sys.argv = [sys.argv[0], "1/10"]
src = open("exact_half.py").read(); src = src[:src.index("X11 = T2.const")]
exec(src)
Pc = [2415265875, -9861711750, 17807355225, -18756500400, 12805145925, -5957353050, 1933553655, -440652480, 69937520, -7535520, 522908, -20976, 368]
dK = D_.u0; val = NF.const(0)
for c in Pc: val = val*dK+c
print("P(d) == 0 in K12:", val == 0)
