"""Summarize the logs of endsvd.py: d-sequences by methods (I), (II), (III), the weakest gap of each, and a comparison
with the table of realization/end_profiles/NOTES.md.  Usage: python3 summarize.py NOTES.md LOG [LOG ...]"""
import sys, re, math

def notes_table(fn):
    T = {}
    for line in open(fn):
        s = [x.strip() for x in line.split('|')]
        if len(s) > 4 and s[1].isdigit() and s[2].isdigit():
            T[int(s[1])] = {'start': list(map(int, s[3].split())), 'finish': list(map(int, s[4].split()))}
    return T

def lg(x):
    return -999.0 if x in ('-', None) else math.log10(float(x)) if float(x) > 0 else -999.0

def parse(fn):
    p = None; res = {}; side = None; meth = None
    for line in open(fn):
        m = re.match(r'file \S+\s+p=(\d+)', line)
        if m: p = int(m.group(1)); continue
        m = re.match(r'(start|finish)\s+d_1\.\.d_\d+ \(I\): (.*)', line)
        if m:
            side, meth = m.group(1), 'I'
            res[(side, 'I')] = {'d': list(map(int, m.group(2).split())), 'gap': []}; continue
        m = re.match(r'(start|finish)\s+all-words check \(II\)', line)
        if m: side, meth = m.group(1), 'II'; res[(side, 'II')] = {'d': [], 'gap': []}; continue
        m = re.match(r'(start|finish)\s+raw-word basis \(III\)', line)
        if m: side, meth = m.group(1), 'III'; res[(side, 'III')] = {'d': [], 'gap': []}; continue
        if meth == 'I':
            m = re.search(r'k=\s*(\d+) d=\s*(\d+).*kept s_min=(\S+)\s+dropped s_max=(\S+)', line)
            if m: res[(side, 'I')]['gap'].append((int(m.group(1)), lg(m.group(3)), lg(m.group(4))))
        elif meth in ('II', 'III'):
            m = re.search(r'k=\s*(\d+).*rank=\s*(\d+) d=\s*(\d+)\s+s_rank=(\S+)\s+s_rank\+1=(\S+)', line)
            if m:
                res[(side, meth)]['d'].append(int(m.group(3)))
                res[(side, meth)]['gap'].append((int(m.group(1)), lg(m.group(4)), lg(m.group(5))))
    return p, res

def main():
    T = notes_table(sys.argv[1])
    for fn in sys.argv[2:]:
        p, res = parse(fn)
        for (side, meth), r in sorted(res.items()):
            ref = T.get(p, {}).get(side, [])
            n = len(r['d'])
            agree = 'agrees with NOTES' if r['d'] == ref[:n] else 'DIFFERS from NOTES %s' % ref[:n]
            w = min(r['gap'], key=lambda g: g[1] - g[2]) if r['gap'] else None
            ws = '' if w is None else 'weakest gap at k=%d: kept 1e%.1f, dropped 1e%.1f' % w
            print('p=%2d %-6s (%s) d=%s  %s; %s   [%s]' % (p, side, meth, ' '.join(map(str, r['d'])), agree, ws, fn.split('/')[-1]))

if __name__ == '__main__':
    main()
