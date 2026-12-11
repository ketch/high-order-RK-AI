"""Write my msolve inputs modulo PRIME for the note's 89 second-prime runs (queue_p2nd.txt) and positive controls.

Usage: python3 mkjobs.py QUEUE_P2ND OUTDIR PRIME JOBLIST
Job order in JOBLIST: controls, then E and zE, SE and zSE, zS, then the N-branch splits (rN, tN, sN).
Positive controls (must NOT give [1]): (8,8) with START, END and the nodes of Hairer 1977 Table 7 (H88) or of
DEP 1987b RKN8(6)9FM (D88), plain and with TF, R4a and inequations c_2 != 0, d_8 != 0.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genc

H = 'c2=5/14,c3=5/7,c4=1/7,c5=1/2,c6=6/7,c7=2/7'
D = 'c2=1/20,c3=1/10,c4=3/10,c5=1/2,c6=7/10,c7=9/10'
CTRL = [
    ('pcH88', 8, 8, 'bhat0,START,c1=0,END,c8=1,' + H),
    ('pcH88TF', 8, 8, 'bhat0,START,c1=0,TF,END,c8=1,R4a,NZc2,NZd8,' + H),
    ('pcD88', 8, 8, 'bhat0,START,c1=0,END,c8=1,' + D),
    ('pcD88TF', 8, 8, 'bhat0,START,c1=0,TF,END,c8=1,R4a,NZc2,NZd8,' + D),
]


def order(name):
    for i, pre in enumerate(('E', 'zE', 'SE', 'zSE', 'zS', 'S', 'rN', 'tN', 'sN')):
        if name.startswith(pre) and (pre != 'E' or not name.startswith('zE')):
            return i
    return 99


if __name__ == '__main__':
    qfile, outdir, prime, joblist = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    jobs = list(CTRL)
    for line in open(qfile):
        x = line.split()
        if len(x) == 5:
            assert x[3] == 'lin'
            jobs.append((x[0], int(x[1]), int(x[2]), x[4]))
    main = sorted(jobs[len(CTRL):], key=lambda j: order(j[0]))
    jobs = jobs[:len(CTRL)] + main
    names = []
    for name, p, n, flags in jobs:
        path = os.path.join(outdir, f'{name}_{prime}.ms')
        nv, npol = genc.write_ms(genc.System(p, n, flags), prime, path)
        print(f'{name} {p} {n} [{flags}]: {nv} variables, {npol} polynomials')
        names.append(f'{name}_{prime}')
    with open(joblist, 'x') as f:
        f.write('\n'.join(names) + '\n')
    print(len(names), 'jobs')
