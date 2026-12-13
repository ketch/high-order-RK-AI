"""Compare the rerun log with interior/checks.log line by line (as multisets of lines).
Ignored: runner lines (###), timing lines, and lines that print seconds."""
import sys, re, collections
def lines(path):
    out = []
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('###') or 'case resources' in l or 'seconds' in l or re.search(r'\d+\.\d+$', l) and 'exact division' in l:
            continue
        out.append(l)
    return out
new = lines(sys.argv[1]); old = lines(sys.argv[2])
cold = collections.Counter(old); cnew = collections.Counter(new)
missing_in_old = [l for l in cnew if l not in cold]
print('rerun lines', len(new), 'distinct', len(cnew))
print('rerun lines not in checks.log:', len(missing_in_old))
for l in missing_in_old: print('  NEW:', l[:200])
end = max(i for i, l in enumerate(old) if 'central cover' in l or 'projective central cover' in l)
missing_in_new = [l for l in collections.Counter(old[:end + 1]) if l not in cnew]
print('checks.log lines (up to the central cover) not in the rerun:', len(missing_in_new))
for l in missing_in_new: print('  OLD:', l[:200])
