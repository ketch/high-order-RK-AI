"""Gain in the event model of ../growth13/count13.py of the caps suggested by the game data (NOTES.md, Section 4).
usage (with count13.py copied next to this file): python3 h1_gain.py
"""
import count13
P = [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)]
for name, caps in [('none (checked rules only)', None),
                   ('H1: caps (2,T)=4, (3,T)=6', {(2, True): 4, (3, True): 6}),
                   ('x = 0 when F_(k+2) exhausted, kappa = 1,2,3', {(1, True): 0, (2, True): 0, (3, True): 0}),
                   ('x = 0, kappa = 2,3 only', {(2, True): 0, (3, True): 0})]:
    f = count13.make(count13.ALL, caps=caps)
    print('%-48s' % name, ' '.join('N%s=%d' % (gh, f(*gh)) for gh in P), ' max over g+h<=6:', max(f(*gh) for gh in P), flush=True)
