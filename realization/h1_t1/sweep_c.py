"""sweep_c.py: family of local counterexamples to T1(3) (cand_c.py construction) and their killability
(exact closure over Q-bar with all nodes, check B's xclos.py).  usage: python3 -B sweep_c.py r_list d_list lam_list seeds [cand_c.py|cand_x1.py]"""
import sys, json, subprocess, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'h1_lemmaIprime_b'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'xc'))  # workstation copy of xclos.py
import xclos
rl = [int(a) for a in sys.argv[1].split(',')]; dlst = [int(a) for a in sys.argv[2].split(',')]
lams = sys.argv[3].split(','); seeds = [int(a) for a in sys.argv[4].split(',')]
script = sys.argv[5] if len(sys.argv) > 5 else 'cand_c.py'
dmin = 7 if script == 'cand_x1.py' else 8
os.makedirs('ex/sweep', exist_ok=True)
for r in rl:
    for d in dlst:
        if d < max(dmin, r + 3): continue
        for lam in lams:
            for sd in seeds:
                pre = 'ex/sweep/%s_%d_%d_%s_%d' % (script[5:7], r, d, lam.replace('/', 'o').replace('-', 'm'), sd)
                pr = subprocess.run([sys.executable, '-B', script, str(r), str(d), lam, '1', pre, str(sd)], capture_output=True, text=True)
                if pr.returncode: print(json.dumps(dict(r=r, d=d, lam=lam, seed=sd, err=pr.stderr.strip().split('\n')[-1][:100])), flush=True); continue
                vb = subprocess.run([sys.executable, '-B', 'verify_block.py', pre + '.json', pre + '_U.json', '1000003', '0,1' + ('' if lam in ('0',) or '/' in lam else ',' + lam)], capture_output=True, text=True).stdout
                rows = [x + [0] for x in json.load(open(pre + '.json'))]
                try:
                    out, S, Sb = xclos.analyze(rows, random.Random(1))
                    rec = dict(r=r, d=d, lam=lam, seed=sd, x=out['x'], b=out['b'], mono=out['mono'], levels=out['dims'],
                               closure=out['closure'], killable=out['full'], block_valid_mod_p=('VALID' in vb))
                except Exception as e:
                    rec = dict(r=r, d=d, lam=lam, seed=sd, err='xclos: ' + str(e)[:80])
                print(json.dumps(rec), flush=True)
