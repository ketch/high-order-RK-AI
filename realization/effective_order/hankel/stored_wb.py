"""Window bound W (tri_bound.window_bound) at stored methods: a positive control (W <= s must hold) and data.
Usage: python3 stored_wb.py <p> <file> [<file> ...]   (numerical ranks, mpmath 60 digits, tol 1e-35)."""
import sys
from mpmath import mp, mpf
import catlib as L
from stored import load, alpha_words, num_rank
from tri_bound import window_bound
mp.dps = 60
p = int(sys.argv[1])
for fn in sys.argv[2:]:
    A, b, _, s = load(fn)
    aw, _ = alpha_words(A, b, s, p - 1)
    gam = {L.word_tree(w): v for w, v in aw.items()}
    W, arg = window_bound(gam, p, lambda M: num_rank(M)[0])
    print('%s s=%d p=%d: W = %d at %s %s' % (fn.split('/')[-1], s, p, W, arg, 'OK' if W <= s else 'VIOLATION'))
