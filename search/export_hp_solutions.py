"""Write hp_projected.py end points as solution files in the search/solutions layout.

Usage: python3 export_hp_solutions.py TAG1,TAG2,... [TAG=note ...]   (TAG = khashin_j9, moenius10_j11, ...)
Reads hp_out/x_TAG_trunc.npy and writes solutions_hp/s13_p9_hpproj_TAG.txt.
"""
import sys, os
import numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import hp_projected as hp
fp = hp.FP(320); mp.mp.dps = 110
out = os.path.join(HERE, "solutions_hp"); os.makedirs(out, exist_ok=True)
notes = dict(a.split("=", 1) for a in sys.argv[2:])
for tag in sys.argv[1].split(","):
    x = np.array([int(s) for s in np.load(os.path.join(HERE, "hp_out", f"x_{tag}_trunc.npy"))], dtype=object)
    r, J = hp.residual_and_jacobian(fp, x)
    sv = hp.singular_values(fp, J)
    nnull = sum(1 for v in sv if v < sv[-1] * mp.mpf(2) ** -160)
    rmax = max(abs(int(v)) for v in r)
    src, j = tag.rsplit("_j", 1)
    fn = os.path.join(out, f"s13_p9_hpproj_{src}_j{j}.txt")
    with open(fn, "w") as fh:
        fh.write(f"# 13-stage explicit RK, order 9; 320-bit fixed point; max |gamma*b.Phi-1| = "
                 f"{mp.nstr(mp.mpf(rmax) / fp.one, 3)}\n")
        fh.write(f"# end point of hp_projected.py {src.replace('moenius', 'moenius:')} {j} trunc (projected descent "
                 f"on the 5-dimensional family, minimizing the residual of the method with stage {j} deleted)\n")
        fh.write(f"# null dimension of J here: {nnull} (singular values {mp.nstr(sv[nnull-1], 3)} then "
                 f"{mp.nstr(sv[nnull], 3)}); {notes.get(tag, '')}\n")
        fh.write("# lines: 'a i j value' and 'b i value'; 75 significant digits\n")
        for k, nm in enumerate(hp.NAMES):
            v = mp.nstr(mp.mpf(int(x[k])) / fp.one, 75)
            fh.write(f"a {nm[1:].replace(',', ' ')} {v}\n" if nm[0] == "a" else f"b {nm[1:]} {v}\n")
    print(fn, nnull)
