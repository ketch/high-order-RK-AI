"""DJ-reducibility screen (check A of seff7_repeated): for an explicit method, every stage influences the output if
all subdiagonal entries a_(k+1,k) and b_s are nonzero (chain k -> k+1 -> ... -> s). Prints the minimum over files of
min_k |a_(k+1,k)| and of |b_s|. Usage: python3 djcheck.py FILE ..."""
import sys
import mpmath as mp
import mpcheck as m
ms = []; bs = []
for fn in sys.argv[1:]:
    A, b, beta, rep, hdr = m.read_method(fn)
    s = len(b)
    ms.append((min(abs(A[k + 1, k]) for k in range(s - 1)), fn.split('/')[-1]))
    bs.append((abs(b[s - 1]), fn.split('/')[-1]))
print(len(ms), 'files; min over files of min_k |a_(k+1,k)|:', mp.nstr(min(ms)[0], 3), min(ms)[1],
      '; min |b_s|:', mp.nstr(min(bs)[0], 3), min(bs)[1])
