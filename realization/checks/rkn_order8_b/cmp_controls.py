"""Compare the author's control inputs ctrlH88lin, ctrlH88TF (modulo 65521) with mine (genc.py, option valeq, which
imposes the fixed nodes c2..c7 as equations, as the author's files do).  Usage: python3 cmp_controls.py AUTHOR_DIR TMPDIR"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genc
import cmpc

H = 'c2=5/14,c3=5/7,c4=1/7,c5=1/2,c6=6/7,c7=2/7'
adir, tdir = sys.argv[1], sys.argv[2]
for name, fl in (('ctrlH88lin', 'bhat0,START,c1=0,END,c8=1,' + H),
                 ('ctrlH88TF', 'bhat0,START,c1=0,TF,END,c8=1,R4a,NZc2,NZd8,' + H)):
    mp = os.path.join(tdir, name + '_mine_valeq_65521.ms')
    if os.path.exists(mp):
        os.remove(mp)
    genc.write_ms(genc.System(8, 8, fl + ',valeq'), 65521, mp)
    print(name, f'[{fl}]', cmpc.compare(os.path.join(adir, name + '_65521.ms'), mp)[1])
