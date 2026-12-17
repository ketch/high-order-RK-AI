import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp; mp.mp.dps = 50
from fractions import Fraction as Fr
import exact_halves as H
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x))
from point1 import *
a = mp.mpf('0.5812831269209576648550754484440414294346')
P = (mp.mpf('0.0895712271087318984865815449557465952189')/a, mp.mpf('1.0692547821613173417889331554415531475925')/a, a, mp.mpf('0.9072103354443564665068454917063468677298')/a, mp.mpf('0.4491550041968610732082000184218617664891'))
print('middle residuals', [mp.nstr(r, 3) for r in middle_residuals(*P)])
for x11 in (mp.mpf('0.40292728377486053'), mp.mpf(1)/3):
    X = full_point(*P, x11)
    print('x11', mp.nstr(x11, 8), [mp.nstr(x, 12) for x in X]); print('  linear residuals', [mp.nstr(r, 3) for r in check(X, x11)])
