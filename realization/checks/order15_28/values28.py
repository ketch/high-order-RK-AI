"""Values printed in the notes, Section 9d, against the certified method (comparison only).   python3 values28.py tmp/author_NOTES_copy.md ../../../search/solutions/s28_p15_realization_first.txt"""
import sys, re
from fractions import Fraction as Fr
from build28 import *
A = [[Fr(0)]*28 for _ in range(28)]; b = [Fr(0)]*28
for l in open(sys.argv[2]):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
    if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
c = [sum(r) for r in A]; h = [1-v for v in c[::-1]]
txt = open(sys.argv[1]).read(); txt = txt[txt.index('**Values**'):txt.index('**Numbers that must not be 0**')]
val_ = {m[0].strip(): Fr(m[1]) for m in re.findall(r"(?:\||,)\s*([A-Za-z][\w/' ]*?) (-?\d+\.\d+)", txt)}; print(len(val_), 'values in the notes')
u = {'xi': c[7]/c[3], 'x': c[7], 'w': c[10], 'w3': c[12], 'w4': c[13], 'c': h[3], 'X': h[13], 'r2': h[1]/h[3], 'r3': h[2]/h[3], 'x6/c': h[5]/h[3], 'x8/c': h[7]/h[3], 'x10/c': h[9]/h[3], "node 12'": h[11], "node 13'": h[12], 'k/d': c[5]/c[3], 'y/d': c[9]/c[3],
     'D': -(h[3]-h[5])*(h[3]-h[6])/(h[5]*h[6])}
F = left_functionals(*[iv(v) for v in (u['xi'], u['x'], u['w'], val_['al'], u['w3'], u['w4'], val_['a4'])]); fl = lambda v: Fr((v.a+v.b)//2, 1 << P); u.update(be=fl(F['be']), a3=fl(F['live'][1][1]), b3=fl(F['live'][1][2]), b4=fl(F['live'][2][2]))
# theta, theta_L from the entries a_54: (1-theta) times the entry of the unmixed stage
r2, r3 = u['r2'], u['r3']; u['th'] = 1-(b[24]*A[24][23]/b[23]/h[3])/((6*r2*r3-4*(r2+r3)+3)/(12*(1-r2)*(1-r3))); u['thL'] = 1-6*A[4][3]/c[3]
for k, v in val_.items(): print('  %-9s notes %-28s difference %s' % (k, str(float(v)), '%.1e' % float(v-u[k]) if k in u else 'not read off the tableau (unknown of the certificate)'))
print('b_15 = %.4e; zero weights at the stages' % float(b[14]), [i+1 for i in range(28) if b[i] == 0], '; max node %.4f, min node %.4f' % (float(max(c)), float(min(c))))
print('equal nodes (to 1e-120):', [(i+1, j+1) for j in range(28) for i in range(j) if abs(c[i]-c[j]) < Fr(1, 10**120)])
