"""Compare the trace tau of ChatGPT's verifier (exact_dump output, FLINT fmpq_poly strings) with the independent
Julia computation (tau_julia.jl output) on the same fibres, coefficient by coefficient (reduced representatives
modulo C(a0,D), so equality of the lists is equality in Q[D]/C(a0,D)).
usage: python3 compare_tau.py DUMP JULIA
"""
import sys
from fractions import Fraction


def frac(s):
    return Fraction(s.replace('//', '/'))


dump = {}
for line in open(sys.argv[1]):
    if line.startswith('TAU '):
        tok = line.split()
        a0, n = frac(tok[1]), int(tok[2])
        co = [frac(x) for x in tok[3:]]
        assert len(co) == n
        dump[a0] = co + [Fraction(0)] * (54 - n)
jul = {}
for line in open(sys.argv[2]):
    if line.startswith('TAU '):
        tok = line.split()
        jul[frac(tok[1])] = [frac(x) for x in tok[2:]]
common = sorted(set(dump) & set(jul))
print('fibres in the verifier dump:', [str(x) for x in sorted(dump)])
print('fibres in the Julia output:', [str(x) for x in sorted(jul)])
bad = 0
for a0 in common:
    same = dump[a0] == jul[a0]
    bad += not same
    hb = max(max(abs(c.numerator).bit_length(), c.denominator.bit_length()) for c in jul[a0])
    print('a0 =', a0, ': tau equal in Q[D]/C(a0,D):', same, '(54 coefficients, up to', hb, 'bits)')
print('RESULT', 'all equal' if common and not bad else 'MISMATCH or nothing compared', 'on', len(common), 'fibres')
sys.exit(1 if bad or not common else 0)
