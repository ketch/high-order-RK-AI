"""run3.py: the worst sequences printed in growth13/NOTES.md, Section 2, replayed in count_b's model (all six rules)."""
from count_b import make, ALL
f = make(ALL)
S = {(2, 4): 'A+ B+ r+ A+ B+ r+ r+ B+ r+ r+ r+ B+ r+ r+ r+ r+ rd [<=2]',
     (3, 3): 'A+ B+ r+ A+ B+ r+ r+ A+ r+ r+ r+ r+ r+ r+ B+ r+ r+ r+ r+ r+ r+ rd r+ r+ r+ r+ r+ rd [<=2]',
     (3, 2): 'A+ B+ r+ A+ rd r+ r+ r+ A+ r+ r+ r+ r+ r+ B+ r+ r+ r+ r+ r+ rd [<=2]'}
for gh, sq in S.items():
    r = f(*gh, seq=sq); print(gh, 'NOTES sequence:', r, '-> total', r[0] + r[1] if isinstance(r, tuple) else '', '; N =', f(*gh))
