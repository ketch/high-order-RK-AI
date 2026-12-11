"""Summarize logs/stored_num_*.log: profile classes per (p, s) (entries differing from min(2^j, 2^k)), W vs s,
numerical gaps, positive control."""
import json, glob, collections
R = [json.loads(l) for f in sorted(glob.glob("logs/stored_num_*.log")) for l in open(f)]
print("files:", len(R))
maxdrop = max(float(r["maxdrop"]) for r in R); minkeep = min(float(r["minkeep"]) for r in R)
ctrl = max(float(r["control_max_alpha_minus_gamma"]) for r in R)
print("largest dropped singular value / max entry over all blocks of all files: %.2e" % maxdrop)
print("smallest kept singular value / max entry: %.2e" % minkeep)
print("positive control max |alpha - gamma_beta| on caterpillars of order <= p: %.2e" % ctrl)
groups = collections.defaultdict(lambda: collections.defaultdict(list))
Wtab = collections.defaultdict(collections.Counter)
viol = []
for r in R:
    p, s = r["p"], r["s"]
    diff = tuple(sorted((k, v) for k, v in r["profile"].items()
                        if v != min(2 ** int(k.split(",")[0]), 2 ** int(k.split(",")[1]))))
    groups[(p, s)][diff].append(r["file"])
    Wtab[(p, s)][r["W"]] += 1
    if r["W"] > s:
        viol.append(r["file"])
print("W > s at:", viol if viol else "none")
for key in sorted(groups):
    print("(p,s) = %s: W counts %s" % (key, dict(Wtab[key])))
    for diff, files in groups[key].items():
        print("   %3d files, differs from H-generic at %s" % (len(files), dict(diff) if diff else "none"))
        print("        e.g. %s" % ", ".join(files[:3]))
