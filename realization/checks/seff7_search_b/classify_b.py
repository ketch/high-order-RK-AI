"""Classify refine.jl output from the residual histories.
genuine: some value < 1e-60 reached at most 5 steps after the first value < 1e-15 (fast convergence; a linear
rate of 0.1 per step would need 45 steps); slow: < 1e-15 reached but not genuine; spurious: never < 1e-15.
usage: python3 classify_b.py FILE.sol.ref ...  (prints counts per file; with -v also each genuine line's gap, max|A,b|)"""
import sys
verbose = '-v' in sys.argv
for fn in [a for a in sys.argv[1:] if a != '-v']:
    cnt = {'genuine': 0, 'slow': 0, 'spurious': 0, 'error': 0}
    for ln in open(fn):
        if ' error ' in ln:
            cnt['error'] += 1
            continue
        h = [float(v) for v in ln.split(' hist ')[1].split(' | ')[0].split()]
        i15 = next((i for i, v in enumerate(h) if v < 1e-15), None)
        i60 = next((i for i, v in enumerate(h) if v < 1e-60), None)
        if i15 is not None and i60 is not None and i60 - i15 <= 5:
            c = 'genuine'
        elif i15 is not None:
            c = 'slow'
        else:
            c = 'spurious'
        cnt[c] += 1
        if verbose and c == 'genuine':
            print('   ', ln.split(' | ')[1].strip())
    print(fn, cnt)
