"""Exact tests of Lemma 2 (i), (ii), Lemma 9 and of Lemmas 3-5 / Theorem 10 (stage sequences, seq_tests.py) on
spaces of check B's families (../h1_b/run_fam.py generators) and the own family 'algchain' (fam_x.py).
usage: python3 -B lemma_fam.py FAMILY KMIN KMAX NSPACES SEED NSEQ OUT.log
Spaces: no monomial, b >= 2, x >= 2 (all x, to include x <= 2b - 2).
Per space: Lemma 2 (i) max dim L_c over all nodes (exact, algebraic nodes included) <= b - 1;
Lemma 2 (ii) dim L_0 = b - 1 => no f in E_0 with S f = R f_0; Lemma 9 hypotheses => no such f;
NSEQ random stage sequences (rational nodes) with the checks of seq_tests.analyze_sequence; one 'nohist' sequence
(negative control: the G_c condition dropped).
"""
import sys, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'h1_b'))
import run_fam as RF
from lemi import invariants_q, chain_space
import xclos, seq_tests as ST
from fam_x import gen_algchain

def main():
    fam, kmin, kmax, nsp, seed, nseq, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    rng = random.Random(seed); xr = random.Random(seed + 7); out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    log('# %s k=%d..%d n=%d seed=%d nseq=%d' % (fam, kmin, kmax, nsp, seed, nseq))
    seen = set(); tested = 0; attempts = 0; t0 = time.time()
    st = dict(L2i_viol=0, L2ii_hyp=0, L2ii_viol=0, L9_hyp=0, L9_viol=0, nohyp=0, nohyp_exists=0,
              seq=0, seq_kill=0, seq_fail=0, n_max_by_b={}, nohist=0, nohist_K3fail=0, nohist_over=0, closed_checks=0)
    while tested < nsp and attempts < 200 * nsp:
        attempts += 1
        k = rng.randint(kmin, kmax)
        if fam == 'pointmix': cands = [RF.gen_pointmix(k, rng)]
        elif fam == 'sparsepoly': cands = [RF.gen_sparsepoly(k, rng)]
        elif fam == 'backchain': cands = RF.gen_backchain(k, rng)
        elif fam == 'backward': cands = RF.gen_backward(k, rng)
        elif fam == 'algchain': cands = gen_algchain(k, rng)
        elif fam == 'backsharp':
            k0, ch = rng.choice(RF.SHARP); kk = k0 + rng.randint(0, 2)
            cands = [(chain_space(kk, ch), 'sharp%s' % ch)] + RF.gen_backward(kk, rng, start=chain_space(kk, ch), maxsteps=rng.randint(1, 3))
        else: raise SystemExit('unknown family')
        for W, d in cands:
            if not W: continue
            key = RF.key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W); x, b = inv['x'], inv['b']
            if b < 2 or x < 2 or inv['mono']: continue
            tested += 1
            S = xclos.Space(W)
            L = ST.lemma9(S)
            maxL = max([dk for f, dk in L['Ldims']] + [0])
            flags = []
            if maxL > b - 1: st['L2i_viol'] += 1; flags.append('L2i-VIOL')
            if L['dimL0'] == b - 1:
                st['L2ii_hyp'] += 1
                if L['exists']: st['L2ii_viol'] += 1; flags.append('L2ii-VIOL')
            if L['hyp']:
                st['L9_hyp'] += 1
                if L['exists']: st['L9_viol'] += 1; flags.append('L9-VIOL')
            elif L['dimL0'] != b - 1:
                st['nohyp'] += 1; st['nohyp_exists'] += L['exists']
            seqs = []
            for _ in range(nseq):
                F, G, C = ST.build_sequence(S, xr, prefer=True)
                r = ST.analyze_sequence(S, F, G, C, xr)
                st['seq'] += 1; st['seq_kill'] += r['kill']
                ok = r['K1'] and r['K2'] and r['K3'] and r.get('Z0', True) and r.get('a2', True) and r.get('comm', True) and r.get('nsum', True)
                ok = ok and (r['n'] <= 2 * b - 2 or (r['n'] == 2 * b - 1 and r.get('closed_after_n', False)))
                if r['kill'] and r['n'] > 2 * b - 2: ok = False
                if 'closed_after_n' in r: st['closed_checks'] += 1
                if not ok: st['seq_fail'] += 1; flags.append('SEQ-FAIL')
                nb = st['n_max_by_b'].setdefault(b, 0); st['n_max_by_b'][b] = max(nb, r['n'])
                seqs.append('%d/%d%s%s' % (r['n'], r['len'], 'K' if r['kill'] else '', 'c' if r.get('closed_after_n') else ''))
            F, G, C = ST.build_sequence(S, xr, prefer=True, nohist=True)
            r = ST.analyze_sequence(S, F, G, C, xr)
            st['nohist'] += 1; st['nohist_K3fail'] += not r['K3']; st['nohist_over'] += r['n'] > 2 * b - 2
            log('%sk=%d x=%d b=%d HJ=%d dimS1=%d dimL0=%d maxLc=%d hyp9=%d exists=%d sing=%d seq(n/len)=%s nohist(n=%d,K3=%d) | %s' % (
                ' '.join(flags) + (' ' if flags else ''), len(W[0]) - 1, x, b, inv['HJ'], L['dimS1'], L['dimL0'], maxL, L['hyp'],
                L['exists'], L['sing'], seqs, r['n'], r['K3'], d))
            if flags: log('  basis=%s' % [[int(a) for a in w] for w in W])
    log('# tested %d spaces in %.0f s' % (tested, time.time() - t0))
    log('# %s' % st)

if __name__ == '__main__':
    main()
