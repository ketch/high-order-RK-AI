"""A-A pairs under (H) (any a), both v0 on the family surface F (quartics of implicit.py), with Prop. 3 of [O] (W in L):
proper system in P^4 x P^4 x P^1 x P^1 x Gr(2,5):
  G(v) = 0, G(v') = 0 (five quartics each); o' orthogonal to Jo, tJo, J^2 o; a_1^2 = a_0 a_2 (a_k = B(t^k o, o'));
  the 5x5 matrix B(L(v,w), L'(v',w')) has a kernel of dimension >= 2 (alpha, beta in a chart of Gr(2,5)),
  L(v,w) = <Jv, (w1 t - w0) v, tJv, t(w1 t - w0) v, J^2 v>.
All charts modulo p with msolve; empty everywhere => no solution over Q-bar.  usage: python3 aa1_proj.py p [maxcharts]"""
import sys, itertools, subprocess, sympy as sp, time
t0 = time.time(); p = int(sys.argv[1]); maxch = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
v = sp.symbols('v1:6'); vp = sp.symbols('u1:6'); w, wp = sp.symbols('w wp'); t, r = sp.symbols('t r')
al = sp.symbols('a1:6'); be = sp.symbols('b1:6')
txt = open('tmp/impl_0.out').read(); body = txt[txt.index('[') + 1: txt.rindex(']')]
Gq = [sp.sympify(g.strip().replace('^', '**')) for g in body.split(',')]
V = sum(v[j] * t**(j + 1) for j in range(5)); Vp = sum(vp[j] * t**(j + 1) for j in range(5))
J = lambda f: sp.expand(sp.integrate(f.subs(t, r), (r, 0, t)))
B = lambda f, h: sp.expand(sp.integrate(sp.expand(f * h.subs(t, 1 - t)), (t, 0, 1)))
o = J(V); op = J(Vp)
base = [g for g in Gq] + [g.subs(dict(zip(v, vp)), simultaneous=True) for g in Gq]
base += [B(h, op) for h in (J(o), sp.expand(t * J(o)), J(J(o)))]
a = [B(sp.expand(t**k * o), op) for k in range(3)]
base.append(sp.expand(a[1]**2 - a[0] * a[2]))
def Lb(VV, x, chart):
    u1 = J(VV); u2 = sp.expand(t * VV - x * VV) if chart == 'f' else sp.expand(x * t * VV - VV)
    return [u1, u2, sp.expand(t * u1), sp.expand(t * u2), J(u1)]
def num(e): return sp.expand(sp.fraction(sp.together(e))[0])
base = [num(e) for e in base]
print('setup %.1fs' % (time.time() - t0), flush=True)
Gm = {}
for cl in 'fi':
    for cr in 'fi':
        LL = Lb(V, w, cl); LR = Lb(Vp, wp, cr)
        Gm[cl + cr] = [[B(LL[i], LR[j]) for j in range(5)] for i in range(5)]
nonempty = []; nrun = 0
for ci, cj in itertools.product(range(5), range(5)):
    for cl, cr in itertools.product('fi', repeat=2):
        for P1, P2 in itertools.combinations(range(5), 2):
            if nrun >= maxch: break
            sub = {v[ci]: 1, vp[cj]: 1, al[P1]: 1, al[P2]: 0, be[P1]: 0, be[P2]: 1}
            G = Gm[cl + cr]
            ker = [num(sum(al[i] * G[i][j] for i in range(5))) for j in range(5)] + [num(sum(be[i] * G[i][j] for i in range(5))) for j in range(5)]
            polys = [sp.expand(e.subs(sub)) for e in base + ker]
            polys = [e for e in polys if e != 0]
            names = sorted({str(s_) for e in polys for s_ in e.free_symbols})
            fn = 'tmp/aa1_%d.ms' % p
            bd = [str(e).replace('**', '^').replace(' ', '') for e in polys]
            assert all('(' not in x for x in bd)
            open(fn, 'w').write(','.join(names) + '\n%d\n' % p + ',\n'.join(bd) + '\n')
            pr = subprocess.run(['msolve', '-f', fn, '-g', '2', '-t', '1'], capture_output=True, text=True)
            out = pr.stdout.strip(); assert pr.returncode == 0 and 'rror' not in out + pr.stderr, pr.stderr[-300:]
            nrun += 1; print('chart', nrun, '%.1fs' % (time.time() - t0), flush=True)
            if not out.endswith('[1]:'):
                nonempty.append((ci + 1, cj + 1, cl + cr, P1, P2)); print('NOT EMPTY chart v%d u%d w%s pivots %d,%d:' % (ci + 1, cj + 1, cl + cr, P1, P2), out.split('#---')[-1][:400].replace('\n', ' '), flush=True)
print('p', p, 'charts run', nrun, 'nonempty', len(nonempty), '%.0fs' % (time.time() - t0))
