"""cpp_vs_py.py (check A): the C++ count against the Python count_big.py (whose state reduction is checked by hand in CHECK.md 1.1 and
which equals count13 for g + h <= 12) for the two scenarios behind the proposed bounds, all g, h >= 1 with g + h <= S.
python3 -B cpp_vs_py.py BINARY S"""
import sys, subprocess, threading, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'constants_diag'))
import count_big as cb
def main():
    B, S = sys.argv[1], int(sys.argv[2])
    for name, kw in (('stored', dict(caps={(2, True): 6, (3, True): 12})), ('thm11', dict(capfn=lambda k: k*(k + 1)))):
        t0 = time.time()
        T = {(int(a), int(b)): int(c) for a, b, c in (l.split() for l in subprocess.run([B, name, str(S)], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip())}
        f = cb.make(**kw)
        bad = [(g, h, T[g, h], f(g, h)) for (g, h) in sorted(T, key=sum) if T[g, h] != f(g, h)]
        print('%-7s pairs %d (g + h <= %d) C++ = Python: %s %s (%.0f s)' % (name, len(T), S, not bad, bad[:5], time.time() - t0), flush=True)
threading.stack_size(1 << 30); t = threading.Thread(target=main); t.start(); t.join()
