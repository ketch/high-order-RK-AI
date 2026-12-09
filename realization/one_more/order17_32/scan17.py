"""scan17.py D MAXCOLS DELTA...: which powers of f, b are in the row space of Y1 modulo one prime?  (search for multidegrees; not part of the proof)"""
import sys, os
import prove17, prove, numpy as np, time
D = int(sys.argv[1]); lim = int(sys.argv[2]); W = os.environ['WORK']
for d in sys.argv[3:]:
    dl = tuple(map(int, d.split(','))); t0 = time.time(); M = prove.Matrix('Y1', D, dl); n = len(M.cols)
    if n > lim: print(d, n, 'columns: skipped'); continue
    out = W+'/scan_%d.bin' % os.getpid(); prove.elim(M.C, M.V, n, 2**31-19, out); R, k, I, fr, T = prove.read(out); bad = set(T[:, 0].tolist()); ok = []
    for x in ('f', 'b'):
        for i in range(1, dl[1]+1):
            t = [0]*len(M.names)
            for nm, e in (('n2', dl[0]), ('w1', dl[1]-i), (x, i), ('w2', dl[2]), ('w3', dl[3])): t[M.names.index(nm)] = e
            c = int(M.look(np.array([sum(a*b for a, b in zip(M.w, t))]))[0])
            if c not in bad: ok.append('%s^%d' % (x, i))
    print('D =', D, d, 'rows', len(M.C), 'columns', n, 'rank', R, 'k', k, 'in the row space (times w1, n2, w2, w3 powers):', ok, '%.0f s' % (time.time()-t0), flush=True)
