"""pipe_counts.py KMAX: pipeline one-end counts.  N1(k) = plain pipeline of Theorem 1 of ../quadratic/construct/NOTES.md [P];
N_pipe(k) = best layer sequence of ../quadratic/construct/layers_opt.py (opt(k, tail=5), the setting of its stored sequences.json;
a count under generic independence, confirmed there by check_family.py for the stored sequences k <= 30).  Prints JSON {k: [N_pipe, N1]}."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'quadratic'/'construct'))
K = int(sys.argv[1]); sys.argv = ['x']
import layers_opt as L
print(json.dumps({k: [L.opt(k, 5)[0], L.pipeline(k)] for k in range(4, K + 1)}))
