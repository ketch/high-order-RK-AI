#!/usr/bin/env python3
"""Verify the schedules written in the headers of the author's method files with check B's own verifier."""
import glob, re, sys
import build_check as bc

for f in sorted(glob.glob(sys.argv[1] + '/*_exact.txt')):
    A, b = bc.read_stored(f)
    s = max([i for i, _ in A] + list(b))
    hdr = [l for l in open(f) if l.startswith('# schedule')][0]
    m = re.search(r'in (\d+) steps on (\d+) processors.*: ([\d ]+)$', hdr.strip())
    D, P, steps = int(m.group(1)), int(m.group(2)), [int(x) for x in m.group(3).split()]
    assert len(steps) == s
    lev, deps = bc.levels(s, A)
    width = bc.verify_schedule(s, deps, {i + 1: t for i, t in enumerate(steps)}, D, P)
    print(f'{f.split("/")[-1]}: header schedule valid: {D} steps, {P} processors, widths {width}')
