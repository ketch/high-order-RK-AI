"""Common scale for the complete rational proposal, following crt_full.py."""
import math

def reconstruct(a,M):
    r,s=M,a;v,u=0,1
    limit=math.isqrt(M//2)
    while s>limit:
        q=r//s;r,s=s,r-q*s;v,u=u,v-q*u
    if u==0 or abs(u)>limit or math.gcd(s,u)!=1:return None
    return abs(u)

def common_scale(res, M):
    # Reconstruct a missing factor only when the current multiple is large.
    # The height check below ensures the small multiples are unambiguous.
    half = M // 2
    den = 1
    limit = math.isqrt(half)
    for a in res:
        b = (a * den) % M
        if min(b, M-b) <= limit:
            continue
        u = reconstruct(b, M)
        if u is None or math.gcd(u, M) != 1:
            return None
        den *= u
        if den > limit:
            return None
    z = [(a * den + half) % M - half for a in res]
    if max(map(abs, z)) * den >= M >> 65:
        return None
    return z, den
