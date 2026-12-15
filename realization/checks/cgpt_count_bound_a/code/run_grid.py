"""One generation (step 4) for all q <= qmax and q < K <= 2q+1, modes tri and trigen, modulo P:
dense order exactly K+1 (series), stage errors of valuation q+1, count D(q) + q+1 + Delta(q,K) + #{triangular q<f<K}.
python3 run_grid.py qmax"""
import random, sys
import build as F, verify as V
qmax = int(sys.argv[1])
cnt = 0
tot = {'free': 0, 'surplus': 0, 'slopes': 0}
for mode in ('tri', 'trigen'):
    for q in range(1, qmax + 1):
        for K in range(q + 1, 2 * q + 2):
            rng = random.Random(1000 * q + K)
            st = {}
            N = F.Dcount(q, mode) + F.Delta(q, K) + (q + 1) + F.ntri(q, K)
            tab, B = F.dense(q, rng, mode, N)
            s0 = tab.n
            B = F.generation(tab, B, q, K, rng, mode, stats=st)
            assert tab.n == N
            assert V.series_dense_order(tab.A, B, K + 3) == K + 1
            v = V.valuations(tab.A, tab.c, K + 3)
            assert min(v[s0:]) == q + 1
            if K + 1 <= 9:
                assert V.tree_dense_order(tab.A, B, K + 2) == K + 1
            for k in tot:
                tot[k] += st.get(k, 0)
            cnt += 1
print("step 4, modes tri and trigen:", cnt, "generations with 1 <= q <=", qmax, ", q < K <= 2q+1: dense order exactly K+1,"
      " stated count, stage errors of valuation q+1; free stages", tot['free'], "surplus fronts", tot['surplus'],
      "slopes checked", tot['slopes'])
