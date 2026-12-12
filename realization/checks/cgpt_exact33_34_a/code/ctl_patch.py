"""Negative controls for cgpt/exact33-34 (run on a scratch copy only). Makes repo/cgpt/exact33-34_ctl/: a copy of the scripts whose
common.isolate, in mode 'box', applies one perturbation chosen by the environment:
  CTL_EQ=k        adds 1e-40 to equation k (0-based) of F
  CTL_CENTER=i    shifts the center coordinate i (0-based among the active ones) by 1e-185 (box radius 1e-190)
  CTL_RADIUS=r    uses radius r instead of 1e-190 (a positive variation)
and never writes the box file (the result is printed only)."""
import sys, shutil, pathlib
src = pathlib.Path(sys.argv[1]); dst = src.parent/'exact33-34_ctl'
if dst.exists(): shutil.rmtree(dst)
shutil.copytree(src, dst)
c = (dst/'common.py').read_text()
old = "    elif mode=='box':\n        r=R(radius)\n"
assert c.count(old) == 1
new = ("    elif mode=='box':\n"
       "        radius=os.environ.get('CTL_RADIUS',radius)\n"
       "        r=R(radius)\n"
       "        if 'CTL_EQ' in os.environ:\n"
       "            k0=int(os.environ['CTL_EQ']); F0=F\n"
       "            F=lambda x:[t+R('1e-40') if i==k0 else t for i,t in enumerate(F0(x))]\n"
       "            f,J0=jac(lambda x:F(expand(x)),center)\n"
       "            print('CONTROL: 1e-40 added to equation',k0)\n"
       "        if 'CTL_CENTER' in os.environ:\n"
       "            i0=int(os.environ['CTL_CENTER']); center[i0]=mid(center[i0]+R('1e-185'))\n"
       "            f,J0=jac(lambda x:F(expand(x)),center)\n"
       "            print('CONTROL: center coordinate',i0,'shifted by 1e-185')\n")
c = c.replace(old, new)
old2 = "    path.write_text(json.dumps(obj))"
assert c.count(old2) == 1
c = c.replace(old2, "    if mode=='box': print('CONTROL RUN PASSED (box not written)'); return\n" + old2)
(dst/'common.py').write_text(c)
print('written', dst)
