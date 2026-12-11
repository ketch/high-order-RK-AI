# mkinputs.py: write W.txt, D.txt, E.txt (from b1_polys.txt) and e_sing.txt (from b1_e.txt, ascending coefficients)
P = {l.split()[0]: ''.join(l.split()[1:]) for l in open('b1_polys.txt') if l.strip()}
for k, fn in (('W', 'W.txt'), ('Ds', 'D.txt'), ('Es', 'E.txt')):
    assert '(' not in P[k]
    open(fn, 'w').write(P[k])
e = [int(x) for x in open('b1_e.txt').read().split()]
open('e_sing.txt', 'w').write('+'.join('(%d)*b^%d' % (c, k) for k, c in enumerate(e)).replace('+(-', '-(').replace('(', '').replace(')', ''))
