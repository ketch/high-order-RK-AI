"""How the k = 9 play relates to the k = 10 play (same file): match stages by node."""
import json, sys
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
D = json.load(open(sys.argv[1]))
k10 = D["results"][0]["k10"]; k9 = D["results"][0]["k9"]
key = lambda x: tuple(x)
pos10 = {key(m[0]): i for i, m in enumerate(k10)}
used = set()
for i, (x, H, nu) in enumerate(k9, 1):
    j = pos10.get(key(x))
    if j is None:
        print("k9 stage %d: node not in k10 play" % i); continue
    used.add(j)
    x10, H10, nu10 = k10[j]
    same_nu = nu10[:10] == nu
    tail0 = all(c == ["0"] or all(z == "0" for z in c) for c in nu10[10:])
    print("k9 stage %2d = k10 stage %2d: H %d -> %d, nu equal on P_9: %s, nu10(t^10) zero: %s" % (i, j + 1, H10, H, same_nu, tail0))
print("k10 stages not used:", [(j + 1, k10[j][1]) for j in range(len(k10)) if j not in used])
