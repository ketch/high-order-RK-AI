"""nfit.py RES.json ...: the shape of the count N(g,h) for large g, h (from the table stored by bounds_big.py):
least-squares fit N = A g^2 + B g h + C h^2 + D g + E h + F on 10 <= g, h, g + h <= S, with the largest residual, and sample values."""
import sys, json
import numpy as np
for fn in sys.argv[1:]:
    r = json.load(open(fn)); T = np.array(r['T']); S = r['HT']
    pts = [(g, h) for g in range(10, S) for h in range(10, S) if g + h <= S]
    M = np.array([[g*g, g*h, h*h, g, h, 1] for g, h in pts], float); y = np.array([T[g, h] for g, h in pts], float)
    c = np.linalg.lstsq(M, y, rcond=None)[0]; res = np.abs(M @ c - y).max()
    print('%-9s N ~ %.3f g^2 + %.3f gh + %.3f h^2 + %.2f g + %.2f h + %.1f  (max residual %.1f on %d pairs)' % ((r['scen'],) + tuple(c) + (res, len(pts))))
    print('          N(g,g), g = 10, 20, 30, 40:', [int(T[g, g]) for g in (10, 20, 30, 40)], ' (2g)^2 + 3(2g) + 1:', [4*g*g + 6*g + 1 for g in (10, 20, 30, 40)],
          ' N(g,2), g = 10, 40, 70:', [int(T[g, 2]) for g in (10, 40, 70)], ' N(2,h), h = 10, 40, 70:', [int(T[2, h]) for h in (10, 40, 70)])
