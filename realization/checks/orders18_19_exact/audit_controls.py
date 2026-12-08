"""Controls for the authors' programs (scratch copy COPY): one exact number of their construction is changed by 1e-40 after the root tests; their assertions must fail.
RK21_FIELD=.../field.so python3 audit_controls.py COPY"""
import os, sys, io, contextlib
copy = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(copy, 'cgpt', 'certify-18-19')); import common, halves, certify
iv = common.iv; o18, o19 = certify.isolation18, certify.isolation19
def test(p, key, i):
    def f():
        D = dict((o18 if p == 18 else o19)())
        if i is None: D[key] = D[key]+iv('1e-40')
        else: D[key] = list(D[key]); D[key][i] = D[key][i]+iv('1e-40')
        return D
    certify.isolation18 = certify.isolation19 = f
    try:
        with contextlib.redirect_stdout(io.StringIO()): certify.run(p)
        return 'NOT DETECTED'
    except (AssertionError, ZeroDivisionError) as ex: return 'fails: %s %s' % (type(ex).__name__, ex)
for p, L in ((18, [('k', None), ('x8', None), ('x', 0), ('x', 1), ('nodes', 0), ('xp', None), ('y', 1), ('D', None)]), (19, [('k', None), ('x8', None), ('x', 1), ('s', 2), ('s', 4), ('nodes', 1), ('xp', None), ('y', 2), ('y', 4), ('D', None)])):
    for key, i in L: print('order %d, %s%s changed by 1e-40: %s' % (p, key, '' if i is None else '[%d]' % i, test(p, key, i)), flush=True)
