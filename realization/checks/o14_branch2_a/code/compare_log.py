"""Compare the branch-2 rerun log with cgpt/order14-24/interior/checks.log.
Ignores timing lines ('case resources'), runner markers ('###'), and the Unit line from systemd-run.
Reports rerun lines missing from checks.log (as multisets) and a summary."""
import sys, re
from collections import Counter
def norm(lines):
    out = []
    for l in lines:
        l = l.rstrip('\n')
        if not l or l.startswith('###') or l.startswith('case resources') or l.startswith('Running as unit'):
            continue
        if re.match(r'\s*(Command being timed|User time|System time|Percent of CPU|Elapsed|Average|Maximum resident|Major|Minor|Voluntary|Involuntary|Swaps|File system|Socket|Signals|Page size|Exit status)', l):
            continue
        out.append(l)
    return out
orig = Counter(norm(open(sys.argv[1])))
new = norm(open(sys.argv[2]))
newc = Counter(new)
missing = [l for l in new if newc[l] > orig.get(l, 0)]
print('rerun lines (without timing):', len(new))
print('rerun lines not found in checks.log (multiset):', len(set(missing)))
for l in sorted(set(missing)): print('  NEW:', l[:220])
