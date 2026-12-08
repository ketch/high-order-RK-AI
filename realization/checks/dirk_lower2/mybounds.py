"""Own recomputation of the stage bounds in dirk/lower2/NOTES.md (written before count.py was read).
L_k: lower bounds for d_k, from [D] Lemma E, Lemma B(i), Theorem 9 and from Theorems 1, 2 of the notes.
usage: python3 mybounds.py"""
def delta9(j):                       # smallest Delta with j+1 <= Delta^2+3 Delta+1  ([D], Theorem 9)
    D = 0
    while D*D+3*D+1 < j+1: D += 1
    return D

def dims(typ, p, thm1=True, thm2=True, d10=False):
    q = p//2
    L = {k: 0 for k in range(-1, 7)}
    if typ == 'O': L.update({3: 1, 4: 2, 5: 3, 6: 5})
    elif thm2:     L.update({1: 0, 2: 1, 3: 2, 4: 3, 5: 5, 6: 7})
    else:          L.update({1: 0, 2: 1, 3: 2, 4: 3, 5: 4, 6: 6})
    start = 15 if typ == 'O' else 14          # K >= 15
    for k in range(7, q+1):
        v = L[k-1]+2
        if thm1 and k-2 >= start: v = max(v, L[k-2]+5)
        if 2*k <= p-1 or typ == 'O': v = max(v, L[k-2]+delta9(k-2))
        if d10 and typ == 'O' and k == 10: v = max(v, 14)
        L[k] = v
    return L

def bound(p, types=None, **kw):
    q = p//2; out = {}
    for t in ('OO', 'ON', 'NN'):
        x, y = dims(t[0], p, **kw), dims(t[1], p, **kw)
        if p % 2: n = q+1+x[q]+y[q]+(t == 'OO')
        elif t == 'NN': n = q+x[q]+y[q-1]
        elif t == 'OO': n = q+1+x[q]+y[q-1]
        else: n = q+1+x[q]+y[q-1]             # O end has degree q, N end degree q-1
        out[t] = n
    return out

if __name__ == '__main__':
    P = list(range(12, 41))+[50, 60, 80, 100]
    print('   p before  now   (now by types)')
    for p in P:
        o, n = bound(p, thm1=False, thm2=False), bound(p)
        print('%4d %5d %5d  ' % (p, min(o.values()), min(n.values())), n)
    for p in range(12, 101):
        n = bound(p, thm1=False); q = p//2
        if p < 62:                              # formulas of the notes for ends of type N
            if p % 2 == 0: assert (n['ON'], n['NN']) == (5*q-13, 5*q-12), p
            else: assert (n['ON'], n['NN']) == (5*q-11, 5*q-9), p
        assert min(bound(p).values()) == bound(p)['OO'] or print('min not at OO', p, bound(p))
    print('formulas 5q-13, 5q-12, 5q-11, 5q-9 hold for 12 <= p <= 61 without Theorem 1')
    print('if d_10 >= 14 at every end of type O:', {p: min(bound(p, d10=True).values()) for p in range(18, 31)})
    now = [min(bound(p).values()) for p in range(12, 101)]
    print('p = 12..100:', now)
    print('first p improved:', [p for p in range(12, 101) if min(bound(p).values()) > min(bound(p, thm1=False, thm2=False).values())][:3])
