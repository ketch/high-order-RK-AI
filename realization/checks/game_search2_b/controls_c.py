"""Controls for verify_c.py.
positive: a system checked twice before (game_search s7_B20.json, 17 stages at k = 7; s8_B20.json, 21 at k = 8).
negative: (1) the same systems declared at k+1; (2) one entry of A changed (node of that row re-solved so that
A eta = C eta still holds, if eta_i != 0); (3) one node changed (A eta = C eta then fails).
usage: python controls_c.py s7.json s8.json wm13.json
"""
import json, sys, os, tempfile, random
import verify_c as V

P = V.P


def run(d, tag):
    fd, fn = tempfile.mkstemp(suffix='.json')
    os.close(fd)
    json.dump(d, open(fn, 'w'))
    r = V.check(fn)
    os.remove(fn)
    print(tag, 'admissible:', r['admissible_all_j'], 'dimE_k:', r['dimEk'], 'n:', r['n'], 'Aeta:', r['Aeta'], 'd:', r['d'], flush=True)
    return r


rng = random.Random(5)
for fn in sys.argv[1:]:
    d = json.load(open(fn))
    run(d, f'{fn} as stored (k={d["k"]}):')
    d1 = dict(d); d1['k'] = int(d['k']) + 1
    run(d1, f'{fn} at k+1:')
    n = len(d['nodes'])
    A = [[int(v) % P for v in r] for r in d['A']]
    eta = [int(v) % P for v in d['eta']]
    c = [int(v) % P for v in d['nodes']]
    for trial in range(2):
        i = rng.randrange(n // 2, n)
        while eta[i] == 0:
            i = rng.randrange(n // 2, n)
        j = rng.randrange(0, i)
        A2 = [list(r) for r in A]
        A2[i][j] = (A2[i][j] + rng.randrange(1, P)) % P
        c2 = list(c)
        c2[i] = sum(A2[i][l] * eta[l] for l in range(n)) * V.inv(eta[i]) % P
        d2 = dict(d); d2['A'] = A2; d2['nodes'] = c2
        run(d2, f'{fn} A[{i}][{j}] changed, node re-solved:')
    c3 = list(c); i = n - 1; c3[i] = (c3[i] + 1) % P
    d3 = dict(d); d3['nodes'] = c3
    run(d3, f'{fn} last node changed:')
