"""Midpoint extrapolation with McNaughton's wrap-around schedule (own implementation), compared with the
g_k(j) tables of realization/parallel/lower/logs/profile_midpoint_p*.log.  Usage: python3 mcnaughton.py 8 12 [16]"""
import sys, re
from run_checks import *

def mcnaughton(stages, seq, p, P):
    # chains in the order of seq; slots are steps 1..p-1 on P processors
    T = p - 1
    step = {}
    proc, t = 0, 0
    for j, n in enumerate(seq):
        chain = [(j, i) for i in range(1, n)]
        L = len(chain)
        if t + L <= T:
            for m, st in enumerate(chain):
                step[st] = 1 + t + m
            t += L
            if t == T: proc, t = proc + 1, 0
        else:
            room = T - t
            first = L - room          # first 'first' tasks at the start of the next processor
            for m in range(first):
                step[chain[m]] = 1 + m
            for m in range(room):
                step[chain[first + m]] = 1 + t + m
            proc, t = proc + 1, first
    assert proc <= P or (proc == P and t == 0) or proc < P, proc
    return [0 if st[0] is None else step[st] for st in stages]

def main():
  for p in map(int, sys.argv[1:]):
      seq = list(range(2, p + 1, 2))
      A, b, stages = gragg(seq)
      P = p // 4 + 1
      g = mcnaughton(stages, seq, p, P)
      log = []
      prof, nv = check_all(f"midpoint p={p} McNaughton wrap on {P} processors", A, b, g, p, p, log, rowtest=False)
      print("\n".join(log))
      theirs = {}
      for line in open(f"../../parallel/lower/logs/profile_midpoint_p{p}.log"):
          m = re.match(r'k=(\d+): dimE=(\d+) d_k=(\d+)\s+g_k\(j\)=\[(.*)\]', line)
          if m:
              theirs[int(m.group(1))] = (int(m.group(3)), [int(x) for x in m.group(4).split(',')])
      for k in range(1, p // 2 + 1):
          mine = [gk(prof, k, j) for j in range(0, p + 1)]
          dk = prof[k]['dimX'][0] - (k + 1)
          same = theirs.get(k) == (dk, mine)
          print(f"  k={k}: d_k={dk} (k(k-1)/2={k*(k-1)//2})  g_k(j), j=0..{p}: {mine}  same as the note's log: {same}")
          print(f"        steps with E_k pivots: {[l for l in range(p) if pivE(prof,k,l)>0]}")

if __name__ == '__main__':
    main()
