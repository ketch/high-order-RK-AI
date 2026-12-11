"""Negative controls for chk_modp.py and chk_exact.py (checker A): perturbed systems must be rejected."""
import json
import copy
import chk_modp
import chk_exact

cases = 0
d = json.load(open("gs/res/s7_B20.json"))
for (i, j) in [(10, 3), (16, 15), (5, 0)]:
    e = copy.deepcopy(d)
    e["A"][i][j] = (e["A"][i][j] + 1) % e["P"]
    json.dump(e, open("neg_tmp.json", "w"))
    try:
        chk_modp.check("neg_tmp.json")
        print("NOT REJECTED: A", i, j)
    except AssertionError as ex:
        print("rejected as expected (A[%d][%d] + 1):" % (i, j), str(ex).splitlines()[0][:160])
    cases += 1
e = copy.deepcopy(d)
e["nodes"][8] = e["nodes"][9]           # merge two nodes
json.dump(e, open("neg_tmp.json", "w"))
try:
    chk_modp.check("neg_tmp.json")
    print("NOT REJECTED: nodes")
except AssertionError as ex:
    print("rejected as expected (c_9 := c_10):", str(ex).splitlines()[0][:160])
q = json.load(open("gs/res/qnf7.json"))
e = copy.deepcopy(q)
e["A"][12][9] = "NF(x + 1)"
json.dump(e, open("neg_tmp.json", "w"))
try:
    chk_exact.check("neg_tmp.json")
    print("NOT REJECTED: qnf7")
except AssertionError as ex:
    print("rejected as expected (qnf7, A[12][9] := x+1):", str(ex).splitlines()[0][:200])
