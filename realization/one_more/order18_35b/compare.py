"""compare.py: exact comparison over Q, for X1, X2, X3 and deg q = 5..8, of
 (1) direct.py (written from the text of the NOTES of ../order18_35) with the equations printed by ../order18_35/normal.py,
 (2) direct.py with the generators of prove.py for n2 = w1 = w2 = w3 = 1, S = 2-e1, G = 1-e1+e2, H = eta'-12, b = f c.
In both cases the linear spans over Q of the two lists of equations are compared (after the unknowns N_k of normal.py are eliminated)."""
import subprocess, sys, re, os
from sympy import QQ
from sympy.polys.rings import ring
import direct, prove
NORMAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'order18_35', 'normal.py')
R, *G = ring("r4,r5,r6,r7,r8,f,s,g,m,c,e1,e2,h", QQ); X = dict(zip([str(x) for x in R.symbols], G))

def echelon(L):
    """reduced basis of the linear span"""
    B = []
    for p in L:
        for q in B: p = p-q*p.get(q.LM, QQ(0))
        if p == 0: continue
        p = p.quo_ground(p.LC); B = [q-p*q.get(p.LM, QQ(0)) for q in B]+[p]
    return sorted(B, key=lambda q: q.LM)

def parse(t, val):
    out = R(0)
    for x in re.findall(r'[+-]?[^+-]+', t.replace(' ', '')):
        a = x.split('*'); y = R(QQ(int(a[0])))
        for u in a[1:]: v, e = u.split('^'); y = y*val[v]**int(e)
        out += y
    return out

for name in ('X1', 'X2', 'X3'):
    for D in (5, 6, 7, 8):
        mine = direct.system(name, D)[1]; E = echelon([R.from_dict(dict(p)) for p in mine])
        t = subprocess.run([sys.executable, NORMAL, name, '0', 'msolve', 'deg=%d' % D], capture_output=True, text=True, check=True).stdout.split('\n', 2)
        val = dict(X); val['et'] = X['h']; d = 1-X['c']; val.update(d=d, f1=X['e1']+d, f2=X['e2']+d*X['e1'], f3=d*X['e2'], e3=d*X['h'])
        r = lambda k: X['r%d' % k] if 4 <= k <= D else R(0)
        for k in range(3, 9): val['n%d' % k] = (r(k)-X['c']*r(k+1))*QQ(k+1, k-2)
        a = echelon([parse(p, val) for p in t[2].replace('\n', '').split(',')]) == E
        names, grp, gens = prove.generators(name, D)
        val = dict(X); val.update(n2=R(1), w1=R(1), w2=R(1), w3=R(1), S=2-X['e1'], G=1-X['e1']+X['e2'], H=X['h']-12, b=X['f']*X['c'])
        L = []
        for dg, q in gens:
            p = R(0)
            for mo, co in q.items():
                y = R(QQ(co))
                for v, e in zip(names, mo):
                    if e: y = y*val[v]**e
                p += y
            L.append(p)
        b = echelon(L) == E
        print(name, 'deg q =', D, '| dimension of the span', len(E), '| normal.py equal:', a, '| generators of prove.py equal:', b, flush=True)
