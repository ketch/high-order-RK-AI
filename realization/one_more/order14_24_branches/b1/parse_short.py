"""Parse a univariate polynomial in b written by Singular (short or long format) modulo p."""
import re, flint
def parse(s, p):
    s = s.replace('\n', '').replace(' ', '').replace('*', '').replace('^', '')
    d = {}
    for sign, coef, var, exp in re.findall(r'([+-]?)(\d*)(b?)(\d*)', s):
        if not coef and not var:
            continue
        c = int(coef) if coef else 1
        if sign == '-':
            c = -c
        e = (int(exp) if exp else 1) if var else 0
        d[e] = (d.get(e, 0) + c) % p
    n = max(d)
    return flint.nmod_poly([d.get(i, 0) for i in range(n + 1)], p)
if __name__ == '__main__':
    import sys
    p = int(sys.argv[2])
    e = parse(open(sys.argv[1]).read(), p)
    g = flint.nmod_poly([x % p for x in map(int, open('b1_g.txt').read().split())], p)
    print('deg eliminant', e.degree(), 'deg gcd with g', e.gcd(g).degree())
    print('factor degrees (degree, multiplicity):', sorted((f.degree(), m) for f, m in e.factor()[1]))
