"""Negative tests: corrupted copies of the k = 7 play must be rejected by verify_game.py."""
import copy, json, subprocess, sys
D = json.load(open(sys.argv[1]))
base = D["results"][0]["k7"]
cases = {}
c = copy.deepcopy(base); c[9][2][1] = str(int(c[9][2][1]) + 1); cases["stage 10 nu perturbed"] = c
c = copy.deepcopy(base); c[11][0] = "1/2"; cases["stage 12 node replaced by 1/2"] = c
c = copy.deepcopy(base); c[9][0] = "1"; cases["stage 10 node replaced by 1"] = c
c = copy.deepcopy(base); c[5][0] = c[3][0]; cases["stage 6 node repeats stage 4"] = c
c = copy.deepcopy(base); c = c[:-1]; cases["last stage dropped"] = c
c = copy.deepcopy(base); c[1][1] = 0; cases["stage 2 order 1 -> 0"] = c
c = copy.deepcopy(base); c[16][2] = c[15][2]; cases["stage 17 nu equals stage 16 nu"] = c
for name, play in cases.items():
    E = {"results": [{"k7": play}]}
    fn = "neg_tmp.json"
    json.dump(E, open(fn, "w"))
    r = subprocess.run([sys.executable, "verify_game.py", fn, "k7"], capture_output=True, text=True)
    last = [l for l in r.stdout.splitlines() if l.startswith("FAIL") or l.startswith("ALL")]
    print("%-40s exit=%d  %s" % (name, r.returncode, last[-1] if last else r.stderr[-200:]))
