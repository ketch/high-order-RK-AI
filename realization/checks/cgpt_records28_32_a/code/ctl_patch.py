"""Negative controls for cgpt/certify-records-28-32 (run on a scratch copy only).
Usage: python3 ctl_patch.py CTLREPO   (CTLREPO = hard-linked copy of the scratch repo; the patched files are replaced, not edited in place)
Patches CTLREPO/cgpt/exact33-34/common.py (isolate, mode 'box') so that the environment selects one perturbation:
  CTL_EQ=k        adds CTL_EPS (default 1e-40) to equation k (0-based) of F, at the center and on the box
  CTL_CENTER=i    shifts active center coordinate i by 5 times the box radius
  CTL_RADIUS=r    uses radius r (a positive variation)
and prints the squareness check (number of equations, number of active coordinates) in every box run; the box file is never written.
Also patches predictor.py (CTL_PROFILE=k: adds 1e-60 to the first error profile at live stage k of the seed, inside set_inputs)
and correct.py (CTL_RATIO=i: adds 1e-60 to the enclosure of predictor mark ratio i, inside parameter_box)."""
import sys, os, shutil, pathlib
R = pathlib.Path(sys.argv[1])
def replace(path, old, new):
    t = path.read_text(); assert t.count(old) == 1, (path, old); t = t.replace(old, new)
    os.remove(path); path.write_text(t)   # remove first: the copy is hard-linked
c = R/'cgpt/exact33-34/common.py'
replace(c, "    elif mode=='box':\n        r=R(radius)\n",
 "    elif mode=='box':\n"
 "        radius=os.environ.get('CTL_RADIUS',radius)\n"
 "        r=R(radius)\n"
 "        print('SQUARENESS: equations',len(f),'active coordinates',n,flush=True); assert len(f)==n\n"
 "        if 'CTL_EQ' in os.environ:\n"
 "            k0=int(os.environ['CTL_EQ']); F0=F; eps0=R(os.environ.get('CTL_EPS','1e-40'))\n"
 "            F=lambda x:[t+eps0 if i==k0 else t for i,t in enumerate(F0(x))]\n"
 "            f,J0=jac(lambda x:F(expand(x)),center)\n"
 "            print('CONTROL: added',os.environ.get('CTL_EPS','1e-40'),'to equation',k0,'of',len(f),flush=True)\n"
 "        if 'CTL_CENTER' in os.environ:\n"
 "            i0=int(os.environ['CTL_CENTER']); center[i0]=mid(center[i0]+5*r)\n"
 "            f,J0=jac(lambda x:F(expand(x)),center)\n"
 "            print('CONTROL: active center coordinate',i0,'shifted by 5 radii',flush=True)\n")
replace(c, "    path.write_text(json.dumps(obj))",
 "    if mode=='box': print('CONTROL RUN PASSED (box not written)',flush=True); return\n    path.write_text(json.dumps(obj))")
p = R/'cgpt/certify-records-28-32/predictor.py'
replace(p, "def set_inputs():dense.profile=profile",
 "def set_inputs():\n"
 "    dense.profile=[r[:] for r in profile]\n"
 "    if 'CTL_PROFILE' in os.environ:\n"
 "        k0=int(os.environ['CTL_PROFILE']); dense.profile[k0][2]=dense.profile[k0][2]+R('1e-60')\n"
 "        print('CONTROL: 1e-60 added to profile 1 at live stage',k0,flush=True)")
p2 = R/'cgpt/exact33-34/correct.py'
replace(p2, "def parameter_box():scope['ratios'][:]=scope['RATB']",
 "def parameter_box():\n"
 "    scope['ratios'][:]=scope['RATB']\n"
 "    if 'CTL_RATIO' in os.environ:\n"
 "        i0=int(os.environ['CTL_RATIO']); scope['ratios'][i0]=scope['ratios'][i0]+R('1e-60')\n"
 "        print('CONTROL: 1e-60 added to mark ratio',i0,flush=True)")
print('patched', R)
