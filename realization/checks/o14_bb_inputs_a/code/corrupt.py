"""Write a copy of a whitespace-separated integer file with one entry changed by DELTA (negative controls).

usage: python3 corrupt.py IN OUT LINE INDEX DELTA
  LINE: 0-based line number; INDEX: 0-based token index on that line, or 'lastnz' for the last nonzero token.
For a source table (export.py layout) use LINE of a term line "i j num den" and INDEX 2 (the numerator).
Prints the changed line number, token index, old and new value (abbreviated).
"""
import sys

src, dst, line_no, index, delta = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
with open(src) as fin, open(dst, 'x') as fout:
    for k, line in enumerate(fin):
        if k == line_no:
            tok = line.split()
            if index == 'lastnz':
                i = max(j for j, t in enumerate(tok) if int(t) != 0)
            else:
                i = int(index)
            old = int(tok[i])
            tok[i] = str(old + delta)
            print('changed line', k, 'token', i, 'of', len(tok), 'old', str(old)[:40], 'new', tok[i][:40], flush=True)
            line = ' '.join(tok) + '\n'
        fout.write(line)
