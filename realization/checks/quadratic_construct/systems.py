"""Systems of sequences.json built with my own layers: admissible at k, not at k+1, dim E_k; unit columns in F_k."""
import sys, random, time
from core import *
SEQ = json.load(open(os.path.join(HERE, "..", "..", "quadratic", "construct", "sequences.json")))
if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for k in range(lo, hi + 1):
        for key in (str(k), f"{k}b"):
            if key.endswith("b") and SEQ[key] == SEQ[str(k)]: continue
            t = time.time(); s = build_seq(SEQ[key], k, random.Random(77 + k), verbose="-v" in sys.argv); A = s.full(); pr = profile(A, k + 1)
            good = all(o for _, o in pr[:k + 1]) and not pr[k + 1][1]
            print(f"{key}: base {SEQ[key][1]}, stages {len(A)} (file {SEQ[key][0]}), dim E_j {[d for d, _ in pr[:k+1]]}, admissible at {k} not {k+1}: {good}; "
                  f"distinct nodes {len(set(s.c))}; unit columns in F_k: {zero_units(A, k)} [{time.time()-t:.1f}s]", flush=True)
            assert good and len(A) == SEQ[key][0] == pr[k][0]
