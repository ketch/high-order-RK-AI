"""test_cpp.py BIN S: the C++ count (count_big.cpp) must equal count_big.py for all g, h >= 1 with g + h <= S, in every scenario."""
import sys, subprocess, threading
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import count_big as cb
SC = {'noflags': dict(flags=()), 'none': dict(), 'stored': dict(caps={(2, True): 6, (3, True): 12}), 'thm11': dict(capfn=lambda k: k*(k + 1)),
      'H1': dict(capfn=lambda k: 2*k), 'capk': dict(capfn=lambda k: k), 'cap0': dict(capfn=lambda k: 0),
      'capkF': dict(capfnF=lambda k, nb: k), 'cap0F': dict(capfnF=lambda k, nb: 0)}
def main():
    BIN, S = sys.argv[1], int(sys.argv[2])
    for name, kw in SC.items():
        out = subprocess.run([BIN, name, str(S)], capture_output=True, text=True).stdout.split('\n')
        T = {(int(a), int(b)): int(c) for a, b, c in (l.split() for l in out if l.strip())}
        f = cb.make(**kw)
        bad = [(g, h, T[(g, h)], f(g, h)) for (g, h) in T if T[(g, h)] != f(g, h)]
        print('%-8s pairs %d  equal: %s' % (name, len(T), not bad), bad[:5], flush=True)
threading.stack_size(1 << 28); t = threading.Thread(target=main); t.start(); t.join()
