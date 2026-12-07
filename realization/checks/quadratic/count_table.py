"""Stage counts. f[e] = fewest stages with steps e->e+a, cost h(h+1)/2 if e+a <= (h-a+1)(h-a+2)/2, h >= a,
and e->e+1 at cost e+1.  Minimum for exactly k, and then over k' >= k (higher order also serves)."""
N = 5100
f = [None] * (N + 400); f[0] = 1
for e in range(N + 399):
    if f[e] is None: continue
    def up(k, v):
        if k < len(f) and (f[k] is None or v < f[k]): f[k] = v
    up(e + 1, f[e] + e + 1)
    a = 1
    while a <= 3 * int((e + 1) ** .5) + 5:
        u = 1
        while u * (u + 1) // 2 < e + a: u += 1
        h = u + a - 1; up(e + a, f[e] + h * (h + 1) // 2); a += 1
g = f[:]
for k in range(len(f) - 2, -1, -1): g[k] = min(g[k], g[k + 1])
print("monotone:", all(x < y for x, y in zip(f[:N], f[1:N])))
for p in (4, 7, 11, 12, 20, 40, 48, 50, 52, 100, 200, 1000): print(p, g[p - 1], (p * p - 2 * p + 8) / 4, p * (p - 1) // 2 + 1)
ev = [p for p in range(2, 5000, 2) if g[p - 1] >= (p * p - 2 * p + 8) // 4]; print("even p with ours >= (p^2-2p+8)/4: largest", max(ev))
print("ours < Euler for all p from", max(p for p in range(1, 5000) if g[p - 1] >= p * (p - 1) // 2 + 1) + 1)
tri = lambda M: 1 + M * (M + 1) * (4 * M - 1) // 6
for M in (2, 3, 4, 6, 10, 30, 90): print("M", M, "k", M*(M+1)//2, "theorem", tri(M), "best mixed", g[M*(M+1)//2], "ratio n/k^1.5 %.4f" % (tri(M)/(M*(M+1)/2)**1.5))
# Corollary 2 constants: sup over all k of (n - 1.8856 k^1.5)/k with the next larger triangular number
w = 0
for k in range(1, 200000):
    M = 1
    M = int(((8 * k + 1) ** .5 - 1) / 2)
    while M * (M + 1) // 2 < k: M += 1
    w = max(w, (tri(M) - 4 * 2 ** .5 / 3 * k ** 1.5) / k)
print("sup (n - (4 sqrt2/3) k^1.5)/k for k < 200000, next triangular number: %.3f" % w)
