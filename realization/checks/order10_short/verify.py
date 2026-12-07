"""Stand-alone check of the files tableau_F<P>_*.txt and datum_F<P>_*.txt: A strictly lower triangular, A eta = C eta (eta = 1 for a tableau, so c = A1),
b w eta = <w^1> for ALL words of length <= 9 (1023 words, A eta = C eta not used).   Run: python3 verify.py"""
import glob, re
for fn in sorted(glob.glob('tableau_F*.txt') + glob.glob('datum_F*.txt')):
    P = int(re.search(r'F(\d+)_', fn)[1]); assert P > 10 and all(P % q for q in range(2, int(P**.5) + 1)); A = [[0]*14 for _ in range(14)]; X = {k: [None]*14 for k in ('b', 'c', 'eta')}
    for l in open(fn):
        w = l.split()
        if w[0] == 'a': assert int(w[2]) < int(w[1]); A[int(w[1])-1][int(w[2])-1] = int(w[3])
        elif w[0] in X: X[w[0]][int(w[1])-1] = int(w[2])
    b, c, eta = X['b'], X['c'], X['eta']; assert all((sum(x*y for x, y in zip(r, eta)) - u*v) % P == 0 for r, u, v in zip(A, c, eta)) and (eta == [1]*14 or fn[0] == 'd')
    lev = [(eta, 1)]; bad = []; cnt = []
    for L in range(11):                                         # (w eta, coefficient q of w^1 = q t^L); int_0^1 = q/(L+1)
        bad.append(sum(sum(x*y for x, y in zip(b, v)) % P != q*pow(L + 1, -1, P) % P for v, q in lev)); cnt.append(len(lev))
        lev = [([x*y % P for x, y in zip(c, v)], q) for v, q in lev] + [([sum(a*y for a, y in zip(r, v)) % P for r in A], q*pow(L + 1, -1, P) % P) for v, q in lev]
    print(fn, '\n   c =', c, '\n   b =', b, '\n   eta =', eta, '\n   words of length <= 9:', sum(cnt[:10]), '; violations by length 0..10:', bad); assert not any(bad[:10]) and sum(cnt[:10]) == 1023 and bad[10]
print('OK')
