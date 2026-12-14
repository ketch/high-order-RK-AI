"""Probe: time and size growth of the exact Lemma A assembly of the predictor."""
import json, sys, time
from verify import Stages, assemble, maxdigits
recs = json.load(open("predictor.json"))["stages"]
for n in (20, 40, 60, 80, 100):
    t = time.time()
    A, r, z = assemble(Stages(recs[:n]), check_moments=False)
    print(n, "stages: %.1fs" % (time.time() - t), "max digits A", maxdigits(A), "signed rows", maxdigits(r), flush=True)
