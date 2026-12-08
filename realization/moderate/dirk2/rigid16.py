"""Order 16 with 26 stages from two seeds of order 8 (one at each end): U(7) would have to contain f = t Pi(t)/(t-b), Pi = product over the 7 inner Lobatto
nodes, b = end point of the second seed, and f must vanish under the row int_0^a (a = end point of the first seed, another Lobatto node).  Prints the
smallest |int_0^a f| / int_0^1 |f| over all pairs."""
import mpmath as mp
mp.mp.dps = 40
n = 7; co = [(-1)**(n-k)*mp.binomial(n+1, k+1)*mp.binomial(n+2+k, k) for k in range(n+1)]; nodes = sorted(mp.re(r) for r in mp.polyroots(co[::-1], maxsteps=200, extraprec=200)); out = []
for b in nodes:
    p = [mp.mpf(0), mp.mpf(1)]
    for x in nodes:
        if x != b: p = [(p[i-1] if i else 0)-(x*p[i] if i < len(p) else 0) for i in range(len(p)+1)]
    F = lambda x: sum(c*x**(i+1)/(i+1) for i, c in enumerate(p)); z = [mp.mpf(0)]+[x for x in nodes if x != b]+[mp.mpf(1)]; tot = sum(abs(F(v)-F(u)) for u, v in zip(z, z[1:]))
    for a in nodes:
        if a != b: out.append((abs(F(a))/tot, a, b))
out.sort(); print('pairs', len(out)); [print(mp.nstr(r, 6), 'a', mp.nstr(a, 6), 'b', mp.nstr(b, 6)) for r, a, b in out[:4]]
