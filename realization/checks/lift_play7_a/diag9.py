"""checker A: for the sweep seeds that fail with 'repeated node' at stage 9, print x9(p) = d0/d1 over Q(p) and the used nodes."""
import sys, random
sys.path.insert(0, '.')
from flint import fmpq
from gengine import QField, RFField, embed, coords, det
from construct import opening, PAT7
Q, R = QField(), RFField()
for seed in map(int, sys.argv[1:]):
    rnd = random.Random(seed)
    S8, y, c1, c2 = opening(7, Q, rnd, PAT7)
    S = embed(S8, R, R.from_q)
    h = [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)]
    yy = R.from_q(y)
    B = S.U[5]; u = S.U[4][0]; Dh = S.Dl(h, yy)
    cJ, ct, cu, ch, cD = (coords(R, B, w) for w in (S.J(u), S.tm(u, R.zero), u, h, Dh))
    d0 = det(R, [cJ, ct, ch, cD]); d1 = det(R, [cJ, cu, ch, cD])
    x9 = d0 / d1
    print('seed', seed, 'used', [str(v) for v in S8.used], 'y', y, '| d0 =', d0, '| x9(p) =', x9, '| equals used node:',
          [str(v) for v in S8.used if R.iszero(x9 - R.from_q(v))], flush=True)
