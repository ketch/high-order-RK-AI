"""Post-processing of logs/t1_profiles.log: per-stage combined orders, ERK + 1 against DIRK, same index from each end.
Usage: python3 t1_mismatch.py logs/t1_profiles.log"""
import sys, re
co = {}
name = None
for line in open(sys.argv[1]):
    m = re.match(r"== (\S+)", line)
    if m:
        name = m.group(1)
    m = re.match(r"\s+([LR]) combined orders: (.*)", line)
    if m:
        co[(name, m.group(1))] = [int(x) for x in m.group(2).split(",")]
pairs = [("e12s", "d14f"), ("e13", "d15f"), ("e14s", "d16f"), ("e15", "d17"), ("e16", "d18f"), ("e17", "d19")]
for e, d in pairs:
    for side in "LR":
        E, D = co[(e, side)], co[(d, side)]
        bad = [(i + 1, E[i] + 1, D[i]) for i in range(len(E)) if E[i] != 99 and E[i] + 1 != D[i]]
        print("%s/%s %s: stages (i, ERK_i + 1, DIRK_i) that differ: %s; DIRK stage %d (extra): %d" % (e, d, side, bad, len(D), D[-1]))
