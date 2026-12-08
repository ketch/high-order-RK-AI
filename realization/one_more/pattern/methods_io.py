"""Load the known minimal methods as (A, b, digits): A list of lists, b list (mpmath numbers); digits = reliable decimal digits."""
import json, os
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 110
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..')

def num(t):
    return mp.mpf(Fr(t).numerator) / Fr(t).denominator if '/' in t else mp.mpf(t)

def load_ab(fn):
    a, b = {}, {}
    for l in open(os.path.join(R, fn)):
        w = l.split()
        if not w or w[0] == '#' or w[0] == 'c': continue
        if w[0] == 'a': a[int(w[1]), int(w[2])] = num(w[3])
        elif w[0] == 'b': b[int(w[1])] = num(w[2])
        else: raise ValueError(l)
    s = max(max(b), max(i for i, j in a))
    return [[a.get((i, j), mp.mpf(0)) for j in range(1, s+1)] for i in range(1, s+1)], [b.get(i, mp.mpf(0)) for i in range(1, s+1)]

def stepanov():
    al = mp.sqrt((7+2*mp.sqrt(7))/21); be = mp.sqrt((7-2*mp.sqrt(7))/21); s7 = mp.sqrt(7)
    bas = [1, mp.sqrt(3), s7, mp.sqrt(21), al, be, s7*al, s7*be]
    v = []
    for l in open(os.path.join(R, 'data/stepanov15_order10.txt')):
        w = list(map(int, l.split()))
        if w: v.append(sum(x*y for x, y in zip(w[:8], bas))/w[8])
    assert len(v) == 30+105
    A = [[mp.mpf(0)]*15 for _ in range(15)]; k = 30
    for i in range(15):
        for j in range(i): A[i][j] = v[k]; k += 1
    return A, v[15:30]

def cooper_verner():
    """Written down from memory; the order is verified by the caller (all trees up to order 8)."""
    s = mp.sqrt(21); z = mp.mpf(0)
    rows = [[], [mp.mpf(1)/2], [mp.mpf(1)/4]*2, [mp.mpf(1)/7, (-7-3*s)/98, (21+5*s)/49],
     [(11+s)/84, z, (18+4*s)/63, (21-s)/252],
     [(5+s)/48, z, (9+s)/36, (-231+14*s)/360, (63-7*s)/80],
     [(10-s)/42, z, (-432+92*s)/315, (633-145*s)/90, (-504+115*s)/70, (63-13*s)/35],
     [mp.mpf(1)/14, z, z, z, (14-3*s)/126, (13-3*s)/63, mp.mpf(1)/9],
     [mp.mpf(1)/32, z, z, z, (91-21*s)/576, mp.mpf(11)/72, (-385-75*s)/1152, (63+13*s)/128],
     [mp.mpf(1)/14, z, z, z, mp.mpf(1)/9, (-733-147*s)/2205, (515+111*s)/504, (-51-11*s)/56, (132+28*s)/245],
     [z, z, z, z, (-42+7*s)/18, (-18+28*s)/45, (-273-53*s)/72, (301+53*s)/72, (28-28*s)/45, (49-7*s)/18]]
    A = [r + [z]*(11-len(r)) for r in rows]
    b = [mp.mpf(1)/20]+[z]*6+[mp.mpf(49)/180, mp.mpf(16)/45, mp.mpf(49)/180, mp.mpf(1)/20]
    return A, b

def moenius(idx=0):
    d = json.load(open(os.path.join(R, 'data/moenius13_order9_16_embeddings.json')))
    e = d['embeddings'][idx]['coefficients']; z = mp.mpf(0)
    A = [[z]*13 for _ in range(13)]; b = [z]*13
    for k, v in e.items():
        v = num(str(v))
        if k[0] == 'a':
            i, j = map(int, k[1:].split(',')); A[i-1][j-1] = v
        else: b[int(k[1:])-1] = v
    return A, b

ALL = {
 'CooperVerner(8,11)': (8, cooper_verner, 100),
 'endpoint_rational(8,11)': (8, lambda: load_ab('realization/nonlinear/build/methods/order8_s11.txt'), 100),
 'Moenius(9,13)': (9, moenius, 26),
 'Khashin(9,13)': (9, lambda: load_ab('data/khashin13_order9_refined_S1.txt'), 100),
 'typeA(9,13)': (9, lambda: load_ab('search/solutions/s13_p9_typeA_fixed_mp1500.txt'), 100),
 'Stepanov(10,15)': (10, stepanov, 100),
 'Zhang(11,17)': (11, lambda: load_ab('search/solutions/s17_p11_zhang_rkresearch.txt'), 30),
}
