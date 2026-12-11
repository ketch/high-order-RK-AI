"""Positive and negative controls for pipeline_check.py, and the width count of Prop. 4(b) for R <= 200.
Usage: python3 controls.py"""
import sys, random
sys.argv = ['x', '100000007', '3']                   # prime, seed, no k: pipeline_check defines its functions only
import pipeline_check as pc
import numpy as np
P = pc.P; I = np.int64
q = lambda a, b=1: a % P * pc.inv(b) % P

# 1. classical RK4: caterpillar conditions |w| <= 3 hold, |w| <= 4 fail
A = np.array([[0, 0, 0, 0], [q(1, 2), 0, 0, 0], [0, q(1, 2), 0, 0], [0, 0, 1, 0]], dtype=I)
b = np.array([q(1, 6), q(1, 3), q(1, 3), q(1, 6)], dtype=I)
print("RK4: |w|<=3", pc.caterpillar(A, b, 3), " |w|<=4", pc.caterpillar(A, b, 4), " (expect True False)")
print("RK4 longest chain", pc.longest_chain(A), "(expect 4)")
# RK4 with b perturbed: fails already at |w| <= 0
b2 = b.copy(); b2[1] = (b2[1] + 1) % P
print("RK4 perturbed b: |w|<=3", pc.caterpillar(A, b2, 3), "(expect False)")
# 2. a constructed method with one entry of A perturbed must fail below p
rng = random.Random(5)
A1, c1, layer, SA, h, widths = pc.build_part(6, rng)
Aj, bj = pc.join(A1, c1, 6, A1, c1, 6, rng)
print("R=3 joined: |w|<=13", pc.caterpillar(Aj, bj, 13), "(expect True)")
A3 = Aj.copy(); i, j = 30, 5; A3[i, j] = (A3[i, j] + 1) % P
print("R=3 joined, a_{31,6} perturbed: |w|<=13", pc.caterpillar(A3, bj, 13), "(expect False)")
# 3. the schedule test detects a bad schedule: put every stage of part 2 one step earlier than its predecessor in part 1
n1 = len(A1); n = len(Aj)
step = list(layer) + [h + 1 + (h - layer[n1 - 1 - i]) for i in range(n1)]
bad = list(step); bad[n1] = 0                        # first stage of part 2 at step 0, but it depends on part 1
print("bad schedule detected:", not all(bad[j] < bad[i] for i in range(n) for j in np.nonzero(Aj[i, :i])[0]), "(expect True)")
# 4. width count of Prop. 4(b): max over layers of n - f_{n-1} equals R and f_h = k, for R = 1..200
bad = []
for R in range(1, 201):
    k = R * (R + 1) // 2; h = k + R - 1
    # r_i for i <= h: r(i) = least r with r(r+1)/2 >= i
    r = [0] * (h + 1); x = 0
    for i in range(1, h + 1):
        while x * (x + 1) // 2 < i: x += 1
        r[i] = x
    f = [0] * (h + 1); cnt = 0; i = 1
    for nn in range(1, h + 1):
        while i <= h and i + r[i] - 1 <= nn: cnt += 1; i += 1
        f[nn] = min(k, cnt)
    w = [nn - f[nn - 1] for nn in range(1, h + 1)]
    stages = 1 + sum(w)
    if not (max(w) == R and f[h] == k and stages == pc.N1(k) if R <= 30 else max(w) == R and f[h] == k): bad.append(R)
print("width count R=1..200: max width R and f_h = k (and stages = N1(k) for R <= 30): failures", bad)
