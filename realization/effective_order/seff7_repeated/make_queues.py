"""Write the per-core queue files of the main phase (2026-12-12). Usage: python3 make_queues.py
Common settings (those of seff7_search K12/K17/A1/X3): delta 1e-3 (other pairs), R 100, isc 0.5, unif nodes,
maxit 2000; complex: isci 0.3. Controls (8, 7): 1800 s each; (7, 7): real 2100 s, complex 2400 s per pair."""
cores = [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12]
com = 'R=100 delta=1e-3 isc=0.5 maxit=2000 nodes=unif n=1000000'
ctl = [('C23d1', 8, '2,3', 'd1', 0), ('C23f', 8, '2,3', 'full', 0), ('C67d1', 8, '6,7', 'd1', 0),
       ('C78f', 8, '7,8', 'full', 0), ('C13d1', 8, '1,3', 'd1', 0), ('C38d1', 8, '3,8', 'd1', 0),
       ('X23d1', 8, '2,3', 'd1', 1), ('X23f', 8, '2,3', 'full', 1)]
# (7,7) pairs, most relevant first: near-miss pairs (c_6,c_7), (c_5,c_6), (c_3,c_4), then (1,j), then the rest
order = [(6, 7), (5, 6), (3, 4), (2, 3), (4, 5), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7), (2, 4), (3, 5), (4, 6),
         (5, 7), (2, 5), (3, 6), (4, 7), (2, 6), (3, 7), (2, 7)]
assert len(set(order)) == 20
def ok_d1(i, j):
    return j < 7 or 2 <= i <= 5
runs = []
for cplx in (0, 1):
    for (i, j) in order:
        for mode in ('d1', 'full'):
            if mode == 'd1' and not ok_d1(i, j):
                continue
            runs.append(('%s%d%d%s' % ('Y' if cplx else 'S', i, j, 'd' if mode == 'd1' else 'f'), 7, '%d,%d' % (i, j), mode, cplx))
# interleave real and complex so that both finish for the important pairs
re = [r for r in runs if r[4] == 0]; cx = [r for r in runs if r[4] == 1]
main = []
while re or cx:
    if re: main.append(re.pop(0))
    if cx: main.append(cx.pop(0))
print(len(re), len(cx), 'main runs', len(main))
q = {c: [] for c in cores}
load = {c: 0 for c in cores}
seed = 1000
for k, r in enumerate(ctl):
    q[cores[k]].append(r + (1800,)); load[cores[k]] += 1800
    q[cores[k]].append(('REF', r[0], r[2], r[4])); load[cores[k]] += 1200
for r in main:
    t = 2400 if r[4] else 2100
    c = min(cores, key=lambda c: (load[c], c))
    q[c].append(r + (t,)); load[c] += t
for c in cores:
    with open('queues/main_c%d.q' % c, 'w') as f:
        for x in q[c]:
            if x[0] == 'REF':
                f.write('REF runs/%s.sol %s %d %d\n' % (x[1], x[2], x[3], 30 if x[3] else 60))
                continue
            (name, s, pair, mode, cplx, t) = x
            seed += 1
            f.write('%s tabs=tabs/s%dp7.json rep=%s mode=%s %s %s seed=%d tmax=%d\n' % (
                name, s, pair, mode, com, 'cplx=1 isci=0.3' if cplx else '', seed, t))
    print(c, load[c] / 3600, [x[0] for x in q[c]])
