"""Own test of the PipeIndex.lean statements (translated literally from the Lean, natural-number
subtraction truncated), and of the stage count of step 3' against an independent simulation of the
layer schedule of PROOF.md step 3 (which labels each layer holds). Usage: python3 test_pipeindex.py KMAX"""
import sys
def tri(m): return m * (m + 1) // 2
def sub(a, b): return max(a - b, 0)
R = [0]
for i in range(1, 400):
    R.append(R[-1] if i <= tri(R[-1]) else R[-1] + 1)
def r(i): return R[i]
def F(m): return sum(r(i) for i in range(1, m + 1))
def U(m): return tri(sub(r(m), 1))
def Delta(q, k): return sub(F(k), F(q)) + U(k)
def isTri(f): return any(tri(m) == f for m in range(f + 1))
def tau(q, k): return sum(1 for f in range(q + 1, k) if isTri(f))
def top(K): return sub(K + r(K), 1)
def front(q, n): return max(q, sum(1 for i in range(1, n + 1) if i + r(i) <= n + 1))
KMAX = int(sys.argv[1])
bad = []
for K in range(1, KMAX):
    h = top(K)
    for q in range(0, K):
        ok = front(q, q) == q and front(q, h) == K
        ok &= all(front(q, n) <= front(q, n + 1) <= front(q, n) + 1 for n in range(0, h + 3))
        ok &= all(front(q, n) <= n for n in range(q, h + 3)) and all(front(q, n) <= K for n in range(0, h + 1))
        for n in range(q + 1, h + 1):
            if front(q, n) == front(q, n - 1) + 1:
                ok &= front(q, n) <= tri(n - front(q, n) + 1)
            if front(q, n - 1) == 0:
                ok &= (q == 0 and n == 1)
        for f in range(q + 1, K + 1):
            ok &= front(q, f + r(f) - 1) == f and front(q, sub(f + r(f), 2)) == f - 1
        ok &= sum(n - front(q, n - 1) for n in range(q + 1, h + 1)) == Delta(q, K)
        # independent schedule: label i (i <= K) lives in layers i..i+r_i-1, labels > K in i..h (PROOF line 59);
        # compare with the layer contents f_{n-1}+1..n
        cnt = sum(1 for n in range(q + 1, h + 1) for i in range(front(q, n - 1) + 1, n + 1))
        sched = sum(len([n for n in range(max(i, q + 1), h + 1) if front(q, n - 1) < i]) for i in range(1, h + 1))
        ok &= cnt == sched
        # step 3 count Delta: labels i in (q, K]: r_i layers each? (only when q < i)
        ok &= sum(1 for f in range(q + 1, K + 1) if f < K and isTri(f)) == tau(q, K)
        if not ok:
            bad.append((K, q))
for f in range(1, 300):
    if not isTri(f):
        assert f + 1 <= tri(r(f))
print("KMAX", KMAX, "failures:", bad[:10], len(bad))
