"""Scan JSON files under research/*dirk*/ of Zhang's archive for Butcher matrices and test whether the first row is zero.

usage: python3 -I dirk_json_scan.py ARCHIVE_RESEARCH_DIR
A 'matrix' is any value stored under a key named 'A' (at any depth) that is a list of lists with at least 2 rows
whose rows have lengths equal to the number of rows (square) or 1..n (triangular). An entry is zero if it is 0, a
string that Fraction() parses to 0, or a list/dict all of whose leaves are zero. Reads only; never executes archive code.
"""
import json, glob, os, sys, collections
from fractions import Fraction


def is_zero(x):
    if isinstance(x, bool):
        return not x
    if isinstance(x, (int, float)):
        return x == 0
    if isinstance(x, str):
        try:
            return Fraction(x.strip()) == 0
        except Exception:
            return None  # unparsable (symbolic)
    if (isinstance(x, list) and len(x) == 2 and all(isinstance(y, list) for y in x)
            and all(isinstance(z, str) for y in x for z in y) and x[1] and not all(is_zero(z) for z in x[1])):
        # rational function [numerator coefficients, denominator coefficients] (format of generic-eight.json)
        return all(is_zero(z) for z in x[0])
    if isinstance(x, list):
        r = [is_zero(y) for y in x]
        return None if any(v is None for v in r) else all(r)
    if isinstance(x, dict):
        r = [is_zero(y) for y in x.values()]
        return None if any(v is None for v in r) else all(r)
    return None


def matrices(d, path=''):
    if isinstance(d, dict):
        for k, v in d.items():
            if k == 'A' and isinstance(v, list) and len(v) >= 2 and all(isinstance(r, list) for r in v):
                n = len(v)
                lens = [len(r) for r in v]
                if all(L == n for L in lens) or lens == list(range(1, n + 1)):
                    yield path + '/A', v
            yield from matrices(v, path + '/' + str(k))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from matrices(v, path + '[%d]' % i)


root = sys.argv[1]
files = sorted(glob.glob(os.path.join(root, '*dirk*', '**', '*.json'), recursive=True))
stats = collections.Counter()
nonzero = []
unparsed = []
perfile = {}
for f in files:
    rel = os.path.relpath(f, root)
    top = rel.split('/')[0]
    cls = 'sdirk' if ('sdirk' in top or top.startswith('strict')) else 'dirk'
    try:
        d = json.load(open(f))
    except Exception:
        stats[(cls, 'unreadable')] += 1
        continue
    ms = list(matrices(d))
    if not ms:
        stats[(cls, 'no matrix')] += 1
        continue
    stats[(cls, 'files with matrix')] += 1
    res = []
    for p, A in ms:
        z = is_zero(A[0])
        diag = [A[i][i] if len(A[i]) > i else None for i in range(len(A))]
        res.append((p, len(A), z))
        if z is None:
            unparsed.append((rel, p))
        elif not z:
            nonzero.append((rel, p, len(A), A[0][0] if A[0] else None))
    perfile[rel] = res
    stats[(cls, 'matrices')] += len(ms)
print('JSON files under *dirk*:', len(files))
for k in sorted(stats):
    print(k, stats[k])
print('matrices with nonzero first row:')
for x in nonzero:
    print('  ', x)
print('matrices whose first row could not be parsed:', len(unparsed))
for x in unparsed[:20]:
    print('  ', x)
dirk_files = [f for f in perfile if not ('sdirk' in f.split('/')[0] or f.startswith('strict'))]
nz_files = sorted(set(x[0] for x in nonzero))
print('DIRK (non-SDIRK folders) files with a matrix: %d; with a nonzero first row: %d' % (len(dirk_files), len([f for f in nz_files if f in dirk_files])))
print('SDIRK folders files with a matrix: %d; with a nonzero first row: %d' % (len(perfile) - len(dirk_files), len([f for f in nz_files if f not in dirk_files])))
