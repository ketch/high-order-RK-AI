"""Copy of a result json with t -> alpha t (A -> alpha A, nodes -> alpha nodes); admissibility at k is unchanged
(the polynomial of a word w is multiplied by alpha^|w|). Used to avoid common nodes of the two parts of a join."""
import json, sys
P = 2147483579
d = json.load(open(sys.argv[1])); al = int(sys.argv[3]) % P
d["A"] = [[int(v) * al % P for v in r] for r in d["A"]]
d["nodes"] = [int(v) * al % P for v in d["nodes"]]
d["scaled_by"] = al
json.dump(d, open(sys.argv[2], "w"))
