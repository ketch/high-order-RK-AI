"""Resumable driver for engine60 (check B): the same exact construction, cut into tasks so that
each process stays under about a minute (laptop rule).  Every run loads STATE (pickle), executes
tasks until BUDGET seconds have passed, and saves STATE again.  The order of all random draws and
all choices is that of engine60.main(), so the result is the same data.

Usage: python3 build60.py STATE DATADIR [BUDGET]     (repeat until it prints 'DONE')
"""
import os
import pickle
import sys
import time

from flint import fmpq as Q

from engine import Jf, tmul, evf, eta_moments, first_basis
from engine60 import Grid, with_kinds
from rrealizer import RRealizer, SEL
from ringla import pivots_mod

T0 = time.time()


def log(*a):
    print('[%6.1fs]' % (time.time() - T0), *a, flush=True)


def dense_ids(r, deg):
    """Independent rows of degree >= deg chosen modulo 1000000007 in insertion order (as the recipe's
    basis(deg)); requires deg+1 of them and full column rank."""
    ids = [j for j in r.order if r.deg[j] >= deg]
    S = [r.rows[j][:deg + 1] for j in ids]
    picks = pivots_mod(SEL, [list(c) for c in zip(*S)])
    assert len(picks) == deg + 1
    return [ids[i] for i in picks]


def dump(s, r):
    def sp(c):
        return None if c is None else [[j, str(w)] for j, w in c]
    out = []
    for i in range(len(s.k)):
        out.append({'x': str(s.x[i]), 'k': s.k[i], 'v': s.v[i], 'kind': s.kind.get(i, 'stage'),
                    'f': None if s.f[i] is None else [str(t) for t in s.f[i]],
                    'g': sp(s.g[i]), 'm': sp(s.m[i]), 'spec': r.specs.get(i) if r is not None else None})
    return out


def new_state():
    return {'queue': [('lower_init',)], 'sys': {}, 'real': {}, 'misc': {}}


# ------------------------------------------------------------------ extend as a resumable loop
def ext_start(st, name, h, K, threshold, prev, stopkind):
    st['misc']['ext_' + name] = {'n': h + 1, 'K': K, 'thr': threshold, 'prev': prev, 'stop': stopkind,
                                 'xs': None, 'fs': None, 'fr': None, 'i': 0}


def ext_stop(st, name):
    s = st['sys'][name]
    e = st['misc']['ext_' + name]
    if e['stop'] == 'len152':
        return len(s.k) == 152
    if e['stop'] == 'codim6':
        return 29 - len(first_basis([s.f[i][:29] for i in s.ids(28, 0)])) <= 6
    raise ValueError(e['stop'])


def ext_step(st, name):
    """One stage of extend; returns False when the extension has stopped."""
    s = st['sys'][name]
    e = st['misc']['ext_' + name]
    K, thr = e['K'], e['thr']
    if e['xs'] is None or e['i'] >= len(e['xs']):
        if e['xs'] is not None:
            e['prev'] = e['nu']
            e['n'] += 1
        assert e['n'] < K + 12, 'extend ran out of layers'
        nu = [Q(s.rng.randrange(1, 19))] + [(j + 1) * v for j, v in enumerate(e['prev'])]
        fr = next(k - 1 for k in range(K + 2) if not s.full(k, thr))
        xs = s.new_nodes(e['n'] - min(fr, K - 1))
        fs = [nu]
        for x in reversed(xs[1:]):
            fs.insert(0, tmul(fs[0], x))
        e.update(nu=nu, fr=fr, xs=xs, fs=fs, i=0)
    if ext_stop(st, name):
        return False
    i = e['i']
    k = min(e['fr'] + 1 + i, K)
    s.stage(e['xs'][i], k, e['fs'][i][:k + 1], thr, i > 0)
    e['i'] += 1
    return True


# ------------------------------------------------------------------ finish_predict as tasks
def run_task(st, task, datadir):
    kind = task[0]
    S, Rz, M = st['sys'], st['real'], st['misc']
    if kind == 'lower_init':
        s = with_kinds(Grid(3))
        import json
        data = json.load(open(f'{datadir}/open6.json'))
        for o, x, f, v in data['stages'][1:]:
            s.stage(Q(x), o, [Q(t) for t in f], v)
        S['low'] = s
        return [('layer', 'low', g, 7) for g in [(7, 8, 2), (8, 8, 1), (8, 9, 2), (8, 10, 3), (9, 11, 3),
                                                   (9, 12, 4), (10, 13, 4), (11, 13, 4), (12, 13, 3)]] + [('lower_real',)]
    if kind == 'layer':
        S[task[1]].layer(*task[2], task[3])
        return []
    if kind == 'lower_real':
        s = S['low']
        assert len(s.k) == 41
        Rz['low'] = RRealizer(s, 13, 7, 'low')
        ys = [Q(i, 31) for i in range(1, 5)]
        M['block_low'] = Rz['low'].finish_predict(ys, [s.node() for _ in ys])
        return [('lower_done',)]
    if kind == 'lower_done':
        r = Rz['low']
        reuse = {Q(0): 0, **r.evals}
        ids = dense_ids(r, 13)
        M['low_ids'] = ids
        M['low_marks'] = [reuse[x] for x in reuse]
        log('lower: stages', len(r.s.k), 'marks', M['low_marks'])
        return [('upper_init',)]
    if kind == 'upper_init':
        low = S['low']
        marks = M['low_marks']
        s = with_kinds(Grid(31))
        s.draw = 60
        assert not set(range(1, 15)).intersection(marks)
        for j in range(1, len(low.k)):
            x = low.x[j]
            if j in marks:
                s._add(x, 14, evf(x, 14), 15, None, None); s.kind[j] = 'mark'
            elif j <= 14:
                s._add(x, 13, [Q(int(i == j - 1)) for i in range(14)], 0, None, None); s.kind[j] = 'slot'
            else:
                s._add(x, 0, [Q(0)], 0, None, None); s.kind[j] = 'unused'
        S['up'] = s
        return [('layer', 'up', g, 15) for g in [(14, 14, 3), (14, 14, 1), (15, 15, 1), (15, 15, 2),
                                                  (15, 16, 2), (15, 17, 3)]] + [('upper_ext0',)]
    if kind == 'upper_ext0':
        s = S['up']
        assert len(s.k) == 61
        ext_start(st, 'up', s.k[-1], 28, 15, s.f[-1], 'len152')
        return [('ext', 'up', 'upper_real')]
    if kind == 'ext':
        if ext_step(st, task[1]):
            return [task]
        return [(task[2],)]
    if kind == 'upper_real':
        s = S['up']
        assert len(s.k) == 152
        Rz['up'] = RRealizer(s, 28, 15, 'up')
        ys = [Q(i + 1, 37) for i in range(7)]
        M['block_up'] = Rz['up'].finish_predict(ys, [s.node() for _ in ys])
        return [('upper_done',)]
    if kind == 'upper_done':
        r = Rz['up']
        reuse = {Q(0): 0, **r.evals}
        assert len(r.s.k) == 166 and len(reuse) == 8
        M['up_ids'] = dense_ids(r, 28)
        M['up_reuse'] = reuse
        log('upper: stages', len(r.s.k), 'marks', list(reuse.values()))
        return [('corr_init',)]
    if kind == 'corr_init':
        import json
        s = with_kinds(Grid(29, linear=True))
        data = json.load(open(f'{datadir}/initial.json'))
        for x, o, f, _ in data[1:]:
            s.stage(Q(x), o, [Q(t) for t in f], 0)
        S['co'] = s
        return [('layer', 'co', g, 0) for g in [(6, 6, 1), (6, 7, 2), (7, 7, 1), (7, 8, 2)]] + [('corr_ext0',)]
    if kind == 'corr_ext0':
        s = S['co']
        ext_start(st, 'co', s.k[-1], 29, 0, s.f[-1], 'codim6')
        return [('ext', 'co', 'corr_real')]
    if kind == 'corr_real':
        s = S['co']
        assert len(s.k) == 152, len(s.k)
        d = Q(23, 25)
        ms = list(M['up_reuse'])
        ms.extend(1 - d * x for x in [Q(3, 55), Q(8, 113)])
        for i in range(1, 100):
            if len(ms) == 23:
                break
            y = Q(2 * i + 1, 83)
            if y not in ms:
                ms.append(y)
        assert len(ms) == len(set(ms)) == 23
        M['pool'] = ms
        I, k = 7, 29
        r = RRealizer(s, k, 0, 'co')
        Rz['co'] = r
        xs = [Q(3 * i + 7, 89) for i in range(I)]
        xp = [Q(3 * i + 5, 113) for i in range(I + 1)]
        assert not set(xs + xp).intersection(s.x) and len(set(xs + xp)) == 2 * I + 1
        ps = [eta_moments(ms, d, k + I)]
        for x in reversed(xs):
            ps.insert(0, tmul(ps[0], x))
        fs = [ps[0][:k + 1]] + [Jf(f[:k + 2]) for f in ps[1:]]
        M.update(xs=xs, xp=xp, ps=ps, fs=fs, source={})
        return [('cprep', j) for j in reversed(range(1, I + 1))] + [('cbottom',), ('cchain',)]
    if kind == 'cprep':
        j = task[1]
        r, xp, fs, ps = Rz['co'], M['xp'], M['fs'], M['ps']
        M['source'][j] = r.prep(xp[j], [fs[j]] + fs[:j] + [f[:30] for f in ps[1:j]])
        return []
    if kind == 'cbottom':
        r = Rz['co']
        M['bottom'] = r.prep(M['xp'][0], [M['fs'][0]])
        return []
    if kind == 'cchain':
        r, xs, ps = Rz['co'], M['xs'], M['ps']
        bottom = M['bottom']
        last = bottom
        chain = []
        for j, x in enumerate(xs, 1):
            f = ps[j][:31]
            last = r._append(x, 30, f, [r.R(t) for t in f], min(31, r.s.v[last]), 'chain',
                             {'kind': 'chain', 'j': j}, None, [(last, Q(1))])
            chain.append(last)
        r.s.kind[bottom] = 'bottom'
        M['chain'], M['bt_ids'] = chain, dense_ids(r, 29)
        log('correction: stages', len(r.s.k), 'bottom', bottom, 'chain', chain)
        return [('final',)]
    if kind == 'final':
        import json
        out = st['out']
        json.dump({'lower': dump(S['low'], Rz['low']), 'upper': dump(S['up'], Rz['up']),
                   'correction': dump(S['co'], Rz['co']),
                   'lower_block': M['block_low'], 'upper_block': M['block_up'],
                   'lower_dense_ids': M['low_ids'], 'lower_marks': M['low_marks'],
                   'upper_dense_ids': M['up_ids'], 'upper_marks': list(M['up_reuse'].values()),
                   'pool': [str(x) for x in M['pool']], 'bt_ids': M['bt_ids'], 'bottom': M['bottom'],
                   'chain': M['chain'], 'chain_sources': [M['source'][j] for j in range(1, 8)],
                   'chain_nodes': [str(x) for x in M['xs']],
                   'prep_nodes': [str(x) for x in M['xp']], 'scale': '23/25', 'n': 29, 'e': 29, 'I': 7,
                   'certificates': {'lower': Rz['low'].cert, 'upper': Rz['up'].cert, 'correction': Rz['co'].cert}},
                  open(out, 'w'))
        log('wrote', out)
        return []
    raise ValueError(kind)


def main():
    path, datadir = sys.argv[1], sys.argv[2]
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 35.0
    if os.path.exists(path):
        st = pickle.load(open(path, 'rb'))
    else:
        st = new_state()
        st['out'] = os.path.join(os.path.dirname(os.path.abspath(path)), 'data60.json')
    done = 0
    while st['queue'] and time.time() - T0 < budget:
        task = st['queue'].pop(0)
        t = time.time()
        st['queue'] = run_task(st, task, datadir) + st['queue']
        done += 1
        dt = time.time() - t
        if dt > 5:
            log('task', task[:2], '%.1fs' % dt)
    if st['queue']:
        # (the whole build fits in one run of about 22 s; resuming needs picklable ring values)
        for s in st['sys'].values():
            s.cache = {}
        tmp = path + '.tmp'
        pickle.dump(st, open(tmp, 'wb'))
        os.replace(tmp, path)
    stages = {n: len(s.k) for n, s in st['sys'].items()}
    log('tasks done', done, 'queue', len(st['queue']), 'next', st['queue'][0][:2] if st['queue'] else None, 'stages', stages)
    if not st['queue']:
        print('DONE')


if __name__ == '__main__':
    main()
