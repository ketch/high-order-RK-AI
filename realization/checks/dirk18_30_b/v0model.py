"""v0model.py (check B, Section 4 item 5) [M]. Random v0 in T_6 over F_P; Q_2(v0) = <v0, t v0, t^2 v0, J v0, t J v0,
J^2 v0>; nodes y with a nonzero f in T_9^* such that f(Jw) = 0 and f(tw) = y f(w) for w in Q_2(v0); for each node,
whether its f kills K9 (K9 reduced mod P).   python3 v0model.py P N SEED"""
import sys, os, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from endmod import Field, rref, kernel, rank
from structure import J, T, pad

K9c = [1, -44, 616, -4004, 14014, -28028, 32032, -19448, 4862]   # t^1..t^9

def main():
    P, N, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    F = Field(P); inv = F.inv; rng = random.Random(seed)
    k9 = np.array([c % P for c in K9c], dtype=np.int64)
    stats = {'dimQ2<6': 0, 'nodes': {}, 'two_nonzero': 0, 'kill_one': 0, 'kill_both': 0, 'f_not_unique': 0}
    for _ in range(N):
        v = np.array([rng.randrange(P) for _ in range(6)], dtype=np.int64)
        if not v.any(): continue
        Jv = J(v, P, inv); Tv = T(v)
        Q2 = [pad(v, 9), pad(Tv, 9), pad(T(Tv), 9), pad(Jv, 9), pad(T(Jv), 9), pad(J(Jv, P, inv), 9)]
        if rank(np.array(Q2) % P, P, inv) < 6: stats['dimQ2<6'] += 1; continue
        nodes = {}
        for y in range(P):
            rows = []
            for w in Q2:
                w8 = w[:8]
                rows.append(pad(J(w8, P, inv), 9)); rows.append((pad(T(w8), 9) - y * pad(w8, 9)) % P)
            Kf = kernel(np.array(rows) % P, P, inv)     # f as columns
            if Kf.shape[1]:
                nodes[y] = Kf
        key = len(nodes); stats['nodes'][key] = stats['nodes'].get(key, 0) + 1
        nz = [y for y in nodes if y != 0]
        if any(nodes[y].shape[1] > 1 for y in nodes): stats['f_not_unique'] += 1
        if len(nz) == 2 and 0 in nodes:
            stats['two_nonzero'] += 1
            kills = [all(int(np.dot(nodes[y][:, j], k9) % P) == 0 for j in range(nodes[y].shape[1])) for y in nz]
            if sum(kills) >= 1: stats['kill_one'] += 1
            if sum(kills) == 2: stats['kill_both'] += 1
    print('P = %d, N = %d, K9 mod P = %s' % (P, N, k9.tolist()))
    print(stats)
    t = stats['two_nonzero']
    if t: print('among v0 with nodes {0, y1, y2}: at least one f kills K9: %.4f (2/P = %.4f); both: %.5f (1/P^2 = %.5f)' % (
        stats['kill_one'] / t, 2 / P, stats['kill_both'] / t, 1 / P**2))

if __name__ == '__main__':
    main()
