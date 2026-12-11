"""Remove dead stages (b_i = 0 and no stage depends on them, iterated) from a tableau file with exact entries, renumber,
and write the equivalent smaller tableau (same order, same output for every f). Usage: python3 prune.py IN OUT"""
import sys
from fractions import Fraction as Fr
inp, outp = sys.argv[1:3]
head = []
A = {}
b = {}
for l in open(inp):
    w = l.split()
    if not w:
        continue
    if w[0].startswith('#'):
        head.append(l.rstrip('\n'))
    elif w[0] == 'a':
        if Fr(w[3]) != 0:
            A[(int(w[1]), int(w[2]))] = w[3]
    elif w[0] == 'b':
        if Fr(w[2]) != 0:
            b[int(w[1])] = w[2]
s = max([i for i, j in A] + list(b))
need = set(b) | {1}
stack = list(need)
while stack:
    i = stack.pop()
    for (k, j) in A:
        if k == i and j not in need:
            need.add(j)
            stack.append(j)
keep = sorted(need)
new = {o: n + 1 for n, o in enumerate(keep)}
with open(outp, 'w') as f:
    for h in head:
        f.write(h.replace('explicit Runge-Kutta method, %d stages' % s, 'explicit Runge-Kutta method, %d stages' % len(keep)) + '\n')
    f.write('# dead stages removed by prune.py from a %d-stage tableau: %s (b_i = 0 and no stage depends on them; equivalent method)\n'
            % (s, [i for i in range(1, s + 1) if i not in need]))
    for (i, j), v in sorted(A.items()):
        if i in need:
            f.write('a %d %d %s\n' % (new[i], new[j], v))
    for i, v in sorted(b.items()):
        f.write('b %d %s\n' % (new[i], v))
print(inp, '->', outp, s, '->', len(keep), 'removed', [i for i in range(1, s + 1) if i not in need])
