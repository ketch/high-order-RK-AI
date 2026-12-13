"""Check C-b, step 2 (workstation, python-flint 0.9).

Exact scale resultant Res_c(P, Q) over Z[D, T] from data/PQ.txt (own derivation, code/derive.py), its
factorization over Q, the moving factor C(D, T) and its degrees. Writes data/C.txt (lines "i j coeff" for
D^i T^j). Comparisons (only after C is computed): the curve of check o14_round5_b (data file copied to
data/curve_round5b.txt) and ChatGPT's curve string in bb/ia.json (copied to data/ia.json).
"""
import json
import re
import sys
import time
import flint

W = sys.argv[1] if len(sys.argv) > 1 else '.'
ctx = flint.fmpz_mpoly_ctx.get(('c', 'D', 'T'), 'lex')
ctx2 = flint.fmpz_mpoly_ctx.get(('D', 'T'), 'lex')


def read_PQ(path):
    polys, cur = {}, None
    for line in open(path):
        if line.startswith('#'):
            cur = line.split()[1]
            polys[cur] = {}
            continue
        i, j, k, co = line.split()
        polys[cur][(int(i), int(j), int(k))] = int(co)
    return ctx.from_dict(polys['P']), ctx.from_dict(polys['Q'])


def to2(p):
    """fmpz_mpoly in (c,D,T) not involving c -> fmpz_mpoly in (D,T)."""
    d = {}
    for (i, j, k), co in p.to_dict().items():
        assert i == 0
        d[(j, k)] = int(co)
    return ctx2.from_dict(d)


t0 = time.time()
P, Q = read_PQ(f'{W}/data/PQ.txt')
print('deg P (c,D,T) =', P.degrees(), ' deg Q =', Q.degrees(), flush=True)
R = to2(P.resultant(Q, 'c'))
print('Res_c(P,Q): degrees (D,T) =', R.degrees(), ' time %.1fs' % (time.time() - t0), flush=True)
const, facs = R.factor()
print('factorization of Res_c(P,Q): constant', const)
C = None
for g, e in facs:
    dg = g.degrees()
    if dg[0] + dg[1] <= 1:
        print('   ', g, '^', e)
    else:
        print('    factor of degrees', dg, '^', e)
        assert C is None and e == 1
        C = g
assert C is not None
# normalize: positive leading coefficient in lex order
if int(C.leading_coefficient()) < 0:
    C = -C
print('C: degrees (D,T) =', C.degrees(), ' terms =', len(C.to_dict()), ' content =', C.content())
print('C irreducible over Q: yes (single factor of multiplicity one returned by fmpz_mpoly_factor)')
with open(f'{W}/data/C.txt', 'x') as fh:
    for (i, j), co in sorted(C.to_dict().items(), reverse=True):
        fh.write(f'{i} {j} {co}\n')

# comparison with check o14_round5_b
d5 = {}
for line in open(f'{W}/data/curve_round5b.txt'):
    i, j, co = line.split()
    d5[(int(i), int(j))] = int(co)
C5 = ctx2.from_dict(d5)
print('equal to the curve of o14_round5_b up to sign:', C5 == C or C5 == -C)
# comparison with ChatGPT's bb/ia.json (a = D, b = T)
s = json.load(open(f'{W}/data/ia.json'))['curve'].replace(' ', '')
dd = {}
for term in re.findall(r'[+-]?[^+-]+', s):
    m = re.fullmatch(r'([+-]?)(\d*)\*?((?:a(?:\^\d+)?)?)\*?((?:b(?:\^\d+)?)?)', term)
    assert m, term
    sg = -1 if m.group(1) == '-' else 1
    co = int(m.group(2)) if m.group(2) else 1
    ea = 0 if not m.group(3) else (int(m.group(3)[2:]) if '^' in m.group(3) else 1)
    eb = 0 if not m.group(4) else (int(m.group(4)[2:]) if '^' in m.group(4) else 1)
    dd[(ea, eb)] = dd.get((ea, eb), 0) + sg * co
Cg = ctx2.from_dict(dd)
q = Cg.content()
print("ChatGPT's curve (bb/ia.json) equal to C up to a rational scalar:",
      Cg * int(C.content()) == C * int(q) or Cg * int(C.content()) == -C * int(q))
print('total time %.1fs' % (time.time() - t0))
