"""Independent check of the integer facts used in the blueprint (Sec. 2.3, 4).
Butcher s = N+1 stages; q = floor((p-1)/2), r = floor((s-q)/2), e = max(0, 2r+3-p)."""
import sys

ok = True
PM = 3000


def qr(s, p):
    q = (p - 1) // 2
    return q, (s - q) // 2


def side(s, p):
    return p + 2 <= 2 * s <= 3 * p - 5


fail_small = []
for p in range(1, PM + 1):
    for s in range(1, 2 * p):
        if not side(s, p):
            continue
        q, r = qr(s, p)
        N = s - 1
        e = max(0, 2 * r + 3 - p)
        facts = [r >= 1, 2 * q + 1 <= p, q + r + 2 <= p, r <= N - 2, e <= 1,
                 (N - 1) + q + e < 2 * (q + r),
                 # pivots inside the used stage sets
                 r <= N - 1,            # pair 2 cols pivots 1..r, pair 3 cols pivots 0,2..r
                 N - r >= 2,            # pair 3 rows pivots N-1-t >= N-r >= 2 (stage 1 omitted)
                 r - 1 <= N - 2,        # pair 1 cols pivots 0..r-1 within 0..N-2
                 N - 1 - r >= 0,        # pair 1 rows pivots N-2-t >= N-1-r >= 0
                 N - 1 - r >= 1]        # smaller scheme of hH has >= 1 stage
        if not all(facts):
            if p >= 5:
                ok = False
                print("FAIL", s, p, facts)
            else:
                fail_small.append((s, p))
        # e = 1 exactly when p even and 2s = 3p-6
        if (e == 1) != (p % 2 == 0 and 2 * s == 3 * p - 6):
            ok = False
            print("e-characterization fails", s, p)
print(f"Thm 4.3 index facts for all (s,p), 5<=p<={PM}: {ok}; pairs with p<5 satisfying the side "
      f"conditions but failing some fact: {fail_small}")
print("pairs with p < 5 satisfying p+2<=2s<=3p-5:", [(s, p) for p in range(1, 5) for s in range(1, 10) if side(s, p)])


def useq(K):
    u = [5]
    for n in range(K):
        u.append((4 * u[-1] + 2 * n + 3) // 3)
    return u


u = useq(200)
ok2 = u[:10] == [5, 7, 11, 17, 25, 37, 53, 75, 105, 146]
ok2 &= all(u[n] >= 2 * n + 5 for n in range(201))
ok2 &= all(u[n + 1] > u[n] for n in range(200))
print("u_0..u_9 =", u[:10], "; u_n >= 2n+5 and increasing for n<=200:", ok2)

ok3 = True
for n in range(0, 60):
    for p in range(u[n], u[n] + 1500):
        s = p + n
        if not side(s, p):
            ok3 = False
        if n + 1 <= 59 and p >= u[n + 1]:
            pass
    for p in range(u[n + 1], u[n + 1] + 1500):
        s = p + n + 1
        q, r = qr(s, p)
        if not (p - r >= u[n] and s - 1 - r == (p - r) + n):
            ok3 = False
print("Lemma 5.1 (p >= u_n, s = p+n => side conditions) and Lemma 5.2 (p >= u_{n+1}, s = p+n+1 =>"
      " p-r >= u_n, s-1-r = (p-r)+n), n < 60, 1500 values of p each:", ok3)

# The blueprint's claim that Lemma 5.2's first part holds with u_n replaced by ANY natural U
ok4 = True
bad = []
for U in range(0, 400):
    for n in range(0, 50):
        lo = (4 * U + 2 * n + 3) // 3
        for p in range(lo, lo + 200):
            s = p + n + 1
            q, r = qr(s, p)
            if not (U <= p - r):
                ok4 = False
                bad.append((U, n, p))
print("for all U<400, n<50, p in [(4U+2n+3)/3, +200): U <= p - r:", ok4, bad[:5])

# base case D(0): for p >= 5, Thm 4.3 at (s,p) = (p,p); smaller pair (S, S+1), S = p-1-r >= 3
ok5 = True
for p in range(5, 20000):
    s = p
    q, r = qr(s, p)
    S = s - 1 - r
    if not (side(s, p) and S >= 3 and p - r == S + 1):
        ok5 = False
print("D(0) base: for 5<=p<20000, (p,p) satisfies the side conditions and the smaller pair is (S,S+1) "
      "with S>=3:", ok5)
# which smaller orders are needed from D(0) when proving D(1)
need = sorted({(lambda q, r: p - r)(*qr(p + 1, p)) for p in range(u[1], u[1] + 40)})
print("D(1) for p in [7,46] needs D(0) at orders", need[:12], "... (so D(0) beyond p=5 is used)")
# e = 1 pairs actually reached by the induction (s = p+n, p >= u_n)
used = [(p + n, p, n) for n in range(0, 60) for p in range(u[n], u[n] + 2000)
        if p % 2 == 0 and 2 * (p + n) == 3 * p - 6]
print("pairs with e = 1 reached by the induction (s,p,n):", used)
sys.exit(0 if (ok and ok2 and ok3 and ok4 and ok5) else 1)
