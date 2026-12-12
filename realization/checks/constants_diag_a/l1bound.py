"""l1bound.py (check A): the bound N(g,h) <= 2g^2 + 2gh + 3g + 2h + 1, proved by hand from L1 alone (CHECK.md 2.3), against the C++
count with no rules other than the base rules ('noflags') and with all rules ('none'), all g, h >= 1 with g + h <= S.
python3 -B l1bound.py BINARY S"""
import sys, subprocess
B, S = sys.argv[1], sys.argv[2]
for sc in ('noflags', 'none'):
    T = [tuple(map(int, l.split())) for l in subprocess.run([B, sc, S], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()]
    bad = [(g, h, v) for g, h, v in T if v > 2*g*g + 2*g*h + 3*g + 2*h + 1]
    slack = min(2*g*g + 2*g*h + 3*g + 2*h + 1 - v for g, h, v in T if g >= 10 and h >= 10) if int(S) >= 20 else None
    print('%-8s pairs %d, bound holds at all: %s %s; least slack for g, h >= 10: %s' % (sc, len(T), not bad, bad[:3], slack))
