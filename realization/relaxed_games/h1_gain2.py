"""Gains in the event model of ../growth13/count13.py of the weaker caps suggested after H1' was refuted (NOTES2.md, Section B).
usage (with count13.py copied next to this file): python3 h1_gain2.py
"""
import count13
P = [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)]
for name, caps in [('none (checked rules only)', None),
                   ('H1: x <= 2 kappa for kappa = 2, 3', {(2, True): 4, (3, True): 6}),
                   ('x <= kappa for kappa = 1, 2, 3', {(1, True): 1, (2, True): 2, (3, True): 3}),
                   ('x <= kappa for kappa = 2, 3', {(2, True): 2, (3, True): 3})]:
    f = count13.make(count13.ALL, caps=caps)
    print('%-40s' % name, ' '.join('N%s=%d' % (gh, f(*gh)) for gh in P), ' max over g+h<=6:', max(f(*gh) for gh in P), flush=True)
