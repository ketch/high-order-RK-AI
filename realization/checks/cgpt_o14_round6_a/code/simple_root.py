"""Own check: at p = 1000033 the residue a0 is a simple root of the large factor F of H (Ib: 717269, IIa: 180004),
and no small factor of H vanishes there.  Usage: python3 simple_root.py HLINE SMALL a0"""
import sys
p = 1000033
H = [int(v) % p for v in open(sys.argv[1]).readline().split()]
a0 = int(sys.argv[3])
ev = lambda h, x: sum(c*pow(x, j, p) for j, c in enumerate(h)) % p
dH = [j*c % p for j, c in enumerate(H)][1:]
print('H(a0) mod p =', ev(H, a0), " H'(a0) mod p =", ev(dH, a0), ' lc(H) mod p =', H[-1])
for line in open(sys.argv[2]):
    m, n, *f = map(int, line.split())
    print('small factor degree', n-1, 'value at a0 mod p', ev([c % p for c in f], a0))
