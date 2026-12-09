#!/usr/bin/env python3
"""Scan msolve inputs (.ms or any file given). Prints TSV: path, char, nbytes, maxabs_coef, log2, affected."""
import sys, re, os
EXP = re.compile(r'\^\s*\d+')
def scan(path, limit_bytes=None):
    with open(path, 'r', errors='replace') as f:
        l1 = f.readline()
        l2 = f.readline().strip()
        try:
            ch = int(l2)
        except ValueError:
            return (path, 'BAD_CHAR_LINE:' + l2[:20], 0, 0)
        mx = 0
        # stream remaining text, split into polys at commas
        buf = ''
        def proc(poly):
            nonlocal mx
            poly = EXP.sub('', poly.replace(' ', '').replace('\n', ''))
            for term in re.split(r'[+-]', poly):
                if not term: continue
                prod = 1; has = False
                for fac in term.split('*'):
                    if fac.isdigit():
                        prod *= int(fac); has = True
                if has and prod > mx: mx = prod
        while True:
            chunk = f.read(1 << 24)
            if not chunk: break
            buf += chunk
            parts = buf.split(',')
            buf = parts.pop()
            for p in parts: proc(p)
        proc(buf)
    return (path, ch, os.path.getsize(path), mx)
if __name__ == '__main__':
    for p in sys.argv[1:]:
        try:
            path, ch, sz, mx = scan(p)
        except Exception as e:
            print(f"{p}\tERR\t0\t0\t0\t{e}"); continue
        aff = (isinstance(ch, int) and ch > 0 and mx >= 2**31)
        print(f"{path}\t{ch}\t{sz}\t{mx}\t{mx.bit_length()}\t{'AFFECTED' if aff else 'ok'}")
