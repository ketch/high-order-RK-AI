"""Patch applied to a copy of the generated visit10.hpp (work directory w2, never to cgpt/):
print whether the delta jet and the X jet have a visible leading term (known()) on every Newton branch."""
import sys
D = "(6*k*X*X-15*k*X+10*k-4*X*X*X+9*X*X-5*X)"
s = open(sys.argv[1]).read()
old = D + ".o<<flush;"
assert s.count(old) == 1
s = s.replace(old, D + '.o<<" dknown "<<' + D + '.known()<<" Xknown "<<X.known()<<flush;')
open(sys.argv[1], "w").write(s)
