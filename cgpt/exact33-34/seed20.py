"""Export and bound every coefficient using the independently checked seed-20 construction."""
import sys,os,runpy
from pathlib import Path
root=Path(__file__).resolve().parents[2]; checks=root/'realization/checks/orders20_23_exact'; source=root/'realization/moderate/explicit20b'
work=Path(sys.argv[1]); pre=Path(sys.argv[2])
sys.path.insert(0,str(checks))
from ballc import *
sys.argv=list(map(str,[checks/'second20.py',pre/'joint20.pkl',source/'data/s20_47_e2_1.first.json',source/'data/s20_47_e2_1.json',pre/'op20.json',pre/'pred20.pkl',root/'search/solutions/s47_p20_cgpt.txt',root/'search/solutions/s47_p20_cgpt.txt',4000,work/'seed20.txt']))
# All mathematical work including the join precedes the optional numerical tree survey.
src=Path(sys.argv[0]).read_text().split("print('   [N] all rooted trees by spans:")[0]
scope={'__name__':'__main__'}
exec(compile(src,sys.argv[0],'exec'),scope)
entries=[x for row in scope['A'] for x in row]+scope['bb']
for x,line in zip(entries,(work/'seed20.txt').read_text().splitlines(),strict=True):
    assert abs(x-R(line.split()[-1]))<R('1e-290')
print('All seed entries have absolute export error below 1e-290.')
