"""degmodp.py SYSFILE PRIME OUT.sing
Singular input: homogenize the system over Q (variable h, each polynomial with its degree over Q),
map to characteristic PRIME, Groebner basis, and print
  dim of the cone (<= 1 means: finitely many projective zeros modulo p),
  deg X_p (Singular mult, = degree of the projective scheme when the cone has dimension 1),
  dim of the cone of J + <h> (0 means: no zeros at infinity modulo p),
  the affine degree (vdim of the dehomogenized ideal).
'extra' lines of SYSFILE are ignored."""
import sys
sysfile, prime, out = sys.argv[1:4]
lines = [l for l in open(sysfile) if l.strip() and not l.strip().startswith('#')]
vars_ = lines[0].split(':', 1)[1].split()
polys = []
for l in lines[1:]:
    nm, ex = l.split(':', 1)
    if nm.strip().startswith('extra'):
        continue
    ex = ex.strip()
    assert '(' not in ex and '/' not in ex
    polys.append(ex)
V = ','.join(vars_)
with open(out, 'w') as fh:
    fh.write('ring r0=0,(%s,h),dp;\n' % V)
    fh.write('ideal F=%s;\n' % ',\n'.join(polys))
    fh.write('ideal FH=homog(F,h);\n')    # each generator homogenized with its degree over Q
    fh.write('ring rp=%s,(%s,h),dp;\noption(redSB);\nideal J=imap(r0,FH);\n' % (prime, V))
    fh.write('int t0=timer; ideal G=std(J);\n')
    fh.write('"p=%s cone dim", dim(G), "deg X_p", mult(G);\n' % prime)
    fh.write('ideal Gi=std(J+ideal(h)); "cone dim at infinity", dim(Gi), " (0: no zeros at infinity)";\n')
    fh.write('ring ra=%s,(%s),dp; ideal Fa=imap(r0,F); ideal Ga=std(Fa); "affine: dim", dim(Ga), "vdim", vdim(Ga);\n' % (prime, V))
    fh.write('"time", timer-t0;\nquit;\n')
