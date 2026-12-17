"""Construct the rational-function hypotheses from nine exact samples."""
import json
from identity import C,HERE,E,Base,setup,fit_candidates
d,z=setup(C)
rho=C.evaluator(['rho'],Base.coerce)({'d':d})[0]
fits=fit_candidates(d,z,rho)
# Scale numerators and denominators together to give monic numerators.
fits=[[[v/num[-1] for v in poly] for poly in (num,den)] for num,den in fits]
def coefficients(values):return [[str(q) for q in v.v.coeffs()] for v in values]
data=[[coefficients(poly) for poly in pair] for pair in fits]
(HERE/'rational_fits.json').write_text(json.dumps(data)+'\n')
(HERE/'quartic.json').write_text(json.dumps(data[1][0])+'\n')
print('Two rational-function candidates generated from nine exact sample points.')
