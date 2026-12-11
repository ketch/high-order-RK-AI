"""Re-reads the stored methods (methods/*.txt, residues modulo the prime in the file name) and checks the caterpillar
conditions (|w| <= p-1 hold, |w| <= p fail) and the longest dependency chain. Usage: python3 recheck_files.py"""
import sys, glob, re
import numpy as np
for fn in sorted(glob.glob('methods/*.txt')):
    Pr = int(re.search(r'_P(\d+)_', fn).group(1)); p = int(re.search(r'linp(\d+)', fn).group(1))
    sys.argv = ['x', str(Pr), '0']
    if 'pipeline_check' in sys.modules: del sys.modules['pipeline_check']
    import pipeline_check as pc
    n = int(re.search(r'/s(\d+)_', fn).group(1)); A = np.zeros((n, n), dtype=np.int64); b = np.zeros(n, dtype=np.int64)
    for line in open(fn):
        if line.startswith('#'): continue
        t = line.split()
        if t[0] == 'a': A[int(t[1]) - 1, int(t[2]) - 1] = int(t[3])
        else: b[int(t[1]) - 1] = int(t[2])
    print(fn, '|w|<=p-1:', pc.caterpillar(A, b, p - 1), '|w|<=p:', pc.caterpillar(A, b, p), 'longest chain', pc.longest_chain(A), flush=True)
