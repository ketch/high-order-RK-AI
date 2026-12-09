"""bounds3.py: stage bounds for DIRK methods if growth 2, 2 is impossible for k >= K0 at ends of type O.   python3 bounds3.py PMAX K0 [K0 ...]
Ends of type N: only what was known (K <= 14 for growth 2, 2).  All other pairs of growth numbers, the dimensions at low degree and the table of
ends: ../../checks/dirk_lower2b/bounds2b.py (variant "all")."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'checks', 'dirk_lower2b'))
import bounds2b as B
P = int(sys.argv[1]); K0s = [int(x) for x in sys.argv[2:]]; old = B.Nst[(2, 2)]
def bound(p, K0):
    q = p//2; B.Nst[(2, 2)] = old; N = B.dims('N', p, 'all'); B.Nst[(2, 2)] = min(old, K0-1); O = B.dims('O', p, 'all'); B.Nst[(2, 2)] = old
    if p % 2: r = (q+1+2*O[q]+1, q+1+O[q]+N[q], q+1+2*N[q])
    else: r = (q+1+O[q]+O[q-1], min(q+1+O[q]+N[q-1], 10**9), q+N[q]+N[q-1])
    return min(r), r
print('   p  known ' + ' '.join('K0=%-3d' % k for k in K0s)+'  ends OO, ON, NN for the first K0')
for p in range(18, P+1):
    b = [bound(p, k) for k in K0s]; kn = bound(p, 15); assert kn[0] == B.bound(p, 'all')[0]
    print('%4d %6d ' % (p, kn[0]) + ' '.join('%-6d' % x[0] for x in b) + '  %s' % (b[0][1],))
print('least d_k, type O, p = %d, K0 = %d:' % (P, K0s[0]), end=' '); B.Nst[(2, 2)] = min(old, K0s[0]-1); print(B.dims('O', P, 'all'))
