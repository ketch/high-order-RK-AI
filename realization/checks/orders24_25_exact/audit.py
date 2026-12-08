"""Two facts about the authors' programs, from a run in a scratch copy: (1) how often a discrete choice is made anew inside Newton's and Krawczyk's steps (must be 0: all choices are replayed); (2) which files of the repository they open.
usage: audit.py COPY SEED.json 24|25|pred|open24|open25"""
import sys, os, runpy
from pathlib import Path
copy = Path(sys.argv[1]).resolve(); seed = str(Path(sys.argv[2]).resolve()); what = sys.argv[3]; C = copy/'cgpt/certify-24'; sys.path.insert(0, str(C)); files = set()
def hook(e, a):
    if e in ('open', 'ctypes.dlopen') and a and isinstance(a[0], (str, os.PathLike)) and str(os.path.abspath(a[0])).startswith(str(copy)) and os.path.isfile(a[0]): files.add(str(Path(a[0]).resolve().relative_to(copy)))
sys.addaudithook(hook); os.environ['RK_CERT_ORDER'] = '25' if what.endswith('25') else '24'
if what.startswith('open'): runpy.run_path(str(C/'open24.py'), run_name='__main__')
else:
    import certificate as ce
    n = [0]; pc, mr = ce.pivot_columns, ce.np.linalg.matrix_rank
    def p(M): n[0] += 1; return pc(M)
    def q(*a, **k): n[0] += 1; return mr(*a, **k)
    ce.pivot_columns = p; ce.np.linalg.matrix_rank = q; nw, kr = ce.newton, ce.krawczyk
    def wrap(f, name):
        def g(*a, **k): m, l = n[0], len(ce.decisions); r = f(*a, **k); print('   %s: new choices %d, recorded choices before and after %d %d' % (name, n[0]-m, l, len(ce.decisions))); return r
        return g
    ce.newton, ce.krawczyk = wrap(nw, 'Newton'), wrap(kr, 'Krawczyk')
    if what == 'pred': sys.argv = ['predict25.py', seed]; runpy.run_path(str(C/'predict25.py'), run_name='__main__')
    else:
        v = ce.initial(); ce.top(v); ids = ce.cols(ce.jac(ce.top, v)[1])
        def fun(x): w = v[:]; [w.__setitem__(i, t) for i, t in zip(ids, x)]; return ce.top(w)
        x = ce.newton(fun, [v[i] for i in ids], 4); ce.krawczyk(fun, x, '1e-135' if what == '24' else '1e-120'); print('   coordinates kept fixed:', [n_ for i, n_ in enumerate('d a x2 x3 x4 x5 x6 y lambda rho y3 y2'.split()) if i not in ids]); runpy.run_path(str(C/'build.py'), run_name='__main__')
print('   files opened:', *sorted(files))
