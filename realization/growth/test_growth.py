"""Tests of PROOF.md from the definitions, exact modulo primes.  Run: python3 test_growth.py   (under 1 minute)
F_k = span of w eta - q C^k eta over words |w|<=k, where w(J,t)1 = q t^|w| and the subtracted column is q C^|w| eta."""
import glob, os, random, re, importlib.util
here = os.path.dirname(os.path.abspath(__file__))
def ech(rows, P):
    """echelon basis from the left: dict pivot -> row"""
    B = {}
    for r in rows: add(B, r, P)
    return B
def add(B, r, P):
    r = [x % P for x in r]
    for j in range(len(r)):
        if r[j]:
            if j in B: f = r[j]; r = [(x - f*y) % P for x, y in zip(r, B[j])]
            else: iv = pow(r[j], -1, P); B[j] = [x*iv % P for x in r]; return True
    return False
def mv(A, v, P): return [sum(a*x for a, x in zip(r, v) if a) % P for r in A]
def spaces(A, d, z, K, P):
    """echelon bases of F_0..F_K.  F_{k+1} = F_k + A F_k + D F_k + (A D^k z - D^{k+1} z/(k+1))"""
    B = {}; out = [dict(B)]; pw = z[:]; new = []
    for k in range(K):
        cand = []
        for v in new: cand += [mv(A, v, P), [x*y % P for x, y in zip(d, v)]]
        Ap = mv(A, pw, P); pw = [x*y % P for x, y in zip(d, pw)]; iv = pow(k + 1, -1, P)
        cand.append([(x - iv*y) % P for x, y in zip(Ap, pw)]); new = []
        for v in cand:
            if add(B, v, P): new.append(v)
        out.append(dict(B))
    return out
def cyclic(A, d, z, P):
    B = {}; new = [z]; add(B, z, P)
    while new:
        v = new.pop()
        for w in (mv(A, v, P), [x*y % P for x, y in zip(d, v)]):
            if add(B, w, P): new.append(w)
    return len(B) == len(z)
def eigcol(B, A, d, P):
    """is there y != 0 in span B with Ay = 0, Dy = la y?  (checked for each node value)"""
    rows = list(B.values()); n = len(d)
    for la in set(d):
        # combination x of rows with A(x.rows)=0 and (D-la)(x.rows)=0
        M = [mv(A, r, P) + [(c - la)*x % P for c, x in zip(d, r)] for r in rows]
        if len(ech(M, P)) < len(rows): return True
    return False
def lemmaP(F, n, first, kmin, A, d, P, name):
    """first = first stage (0-based) where F can be nonzero.  Returns number of k with dim F_{k+1} = dim F_k + 1 < where the conclusion was verified"""
    hit = 0
    for k in range(kmin, len(F) - 1):
        a, b = len(F[k]), len(F[k+1])
        if b == a + 1 and a and not eigcol(F[k], A, d, P):
            assert sorted(F[k]) == list(range(first, first + a)) and sorted(F[k+1]) == list(range(first, first + b)), (name, k, sorted(F[k]), sorted(F[k+1]))
            hit += 1
    return hit
# 1. stored tableaux of order 10 with 14 stages over prime fields: columns and rows
for fn in sorted(glob.glob(here + '/../checks/order10_short/*_F*.txt')):
    P = int(re.search(r'F(\d+)_', fn)[1]); n = 14; A = [[0]*n for _ in range(n)]; X = {k: [0]*n for k in ('b', 'c', 'eta')}
    for l in open(fn):
        w = l.split()
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = int(w[3])
        elif w[0] in X: X[w[0]][int(w[1])-1] = int(w[2])
    At = [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]
    for nm, (M, d, z) in {'columns': (A, X['c'], X['eta']), 'rows': (At, [(1-x) % P for x in X['c']][::-1], X['b'][::-1])}.items():
        F = spaces(M, d, z, 8, P); dims = [len(f) for f in F]
        h = lemmaP(F, n, 1, 2, M, d, P, fn)
        print(os.path.basename(fn), nm, 'dim F_0..F_8 =', dims, '; one-step growths checked:', h); assert dims[6] == 7
# 2. random systems with few distinct nodes: Lemma 1
random.seed(5); P = 10007; tot = used = 0; kinds = {}
for trial in range(60000):
    n = random.randint(5, 11); nodes = [random.randrange(1, P) for _ in range(random.randint(1, 4))]; dens = random.choice((.25, .4, .6, 1))
    A = [[(random.randrange(1, P) if random.random() < dens else 0) if j < i else 0 for j in range(n)] for i in range(n)]
    d = [0] + [random.choice(nodes + [0]) for _ in range(n-1)]; z = [1]*n
    # impose A z = D z through the first column
    for i in range(1, n): A[i][0] = (d[i] - sum(A[i][1:i])) % P
    if not cyclic(A, d, z, P): continue
    tot += 1; h = lemmaP(spaces(A, d, z, 9, P), n, 1, 2, A, d, P, 'random'); used += h
print('random systems: cyclic', tot, '; one-step growths checked', used); assert used > 1000
# 3. Lemma 2: a ninth stage on the type-B openings (dim F_6 = 6 on stages 1..8)
sp = importlib.util.spec_from_file_location('h0o', here + '/../order12/h0_openings.py'); m = importlib.util.module_from_spec(sp)
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
P = m.P; store = []
m.test = lambda MA, MC, m1, ranks, name: store.append((MA, MC, m1))
for _ in range(5): m.typeB()
def rankF(MA, MC, m1, K):
    """F_2..F_K on stages >= 2 in the basis of rows; C given by a matrix that need not be diagonalizable"""
    mul = lambda M, v: [sum(a*x for a, x in zip(r, v)) % P for r in M]
    B = {}; out = []; pw = m1; new = []
    for k in range(1, K):
        cand = [mul(M, v) for v in new for M in (MA, MC)]; Ap = mul(MA, pw); pw = mul(MC, pw); iv = pow(k+1, -1, P)
        cand.append([(x - iv*y) % P for x, y in zip(Ap, pw)]); new = [v for v in cand if add(B, v, P)]; out.append(len(B))
    return out
r = lambda: random.randrange(2, P)
for MA, MC, m1 in store:
    assert rankF(MA, MC, m1, 6) == [1, 2, 4, 5, 6]
    def ext(a, b, c9, a2, b2, n1): return ([x + [0] for x in MA] + [[0]*5 + [b, a, 0]], [x + [0] for x in MC] + [[0]*5 + [b2, a2, c9]], m1 + [n1])   # s A = a r6 + b r5, s C = c9 s + a2 r6 + b2 r5
    gen = rankF(*ext(r(), r(), r(), r(), r(), r()), 6); same = rankF(*ext(1, 0, 1, 0, 0, 1), 6); jordan = rankF(*ext(1, 0, 1, 1, 0, 1), 6)
    print('opening + stage 9: random', gen, '; c_9 = xi, C diagonal', same, '; c_9 = xi, C with a Jordan block', jordan)
    assert gen[-1] == 7 and same[-1] == 7 and jordan[-1] == 6
print('all assertions hold')
