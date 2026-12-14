"""Sum exact valuations and proved inequalities. All weights include geometric multiplicity."""
import sys
from pathlib import Path
w=Path(sys.argv[1])
total=[0]*10
poles=[]
def row(tag,m,*v):
    assert len(v)==len(total)
    a=[m*y for y in v]
    poles.append(-a[-2] if tag=="xx+kx correction" else max(0,-a[-2]))
    total[:]=[x+y for x,y in zip(total,a)]
    print(tag,*a)
print('group X E3 n6 D u T c delta h_bound poles')
inf=0;keys=set()
for line in Path('cases').read_text().splitlines():
    t,p,i,j=line.split()
    raw=(w/f'out-{t}-{i}-{j}').read_text().splitlines()
    assert raw[-1].startswith('done '+t+' ')
    for r in range(int(i),int(j)+1):
        b=raw[r-1]
        k,l,m,e=b.split()[:4];assert k==t and int(l)==r
        assert (k,r) not in keys;keys.add((k,r))
        if k in ['inf','infX']:inf+=int(m)*int(e)
        z=list(map(int,b.split(' vals ')[1].split(' value ')[0].split()))
        a=int(b.split(' value ')[1].split()[0]);c=int(b.split(' cert ')[1])
        row(t+str(l),int(m),*z[:7],z[9],a,3*a-c)
assert inf==87 and inf+185+52==324
print('Newton totals',*total)
row('origin',32,3,9,15,3,12,3,-2,3,36,0)
row('a1',108,1,2,2,0,1,0,0,0,12,0)
row('bXr',390,0,3,1,0,3,0,0,1,6,0)
row('xx',282,-1,-6,-4,0,-7,0,0,-3,-24,0)
row('ki',185,0,-9,-4,0,-7,0,0,-1,-24,0)
row('kx',52,-1,-12,-7,0,-11,0,0,-3,-42,0)
row('xx+kx correction',87,0,0,0,-1,-2,0,0,0,2,0)
row('ed+uc+ns',1,0,1462,423,0,1226,0,0,0,0,0)
row('di',418,0,1,0,-1,-2,0,0,0,2,0)
row('ti',1032,0,0,0,0,1,-1,0,0,-1,0)
row('dz',126,0,0,0,1,0,0,0,0,0,0)
row('tz',312,0,0,0,0,0,1,0,0,0,0)
row('Aq',40,0,2,0,0,0,0,0,0,6,0)
row('Cq',20,0,2,0,0,3,0,0,0,2,0)
row('Aj',72,0,1,0,0,0,0,0,0,3,0)
row('Bj',36,0,1,0,0,1,0,0,0,3,0)
row('Cj',18,0,2,0,0,3,0,0,0,2,0)
row('Bpure',90,0,0,0,0,1,0,0,1,3,0)
row('Cpure',48,0,0,0,0,3,0,0,2,2,0)
for l,m,n,a,b in [(1,9,1,-15,2),(5,9,2,-18,0),(6,18,0,-21,2),(0,3,0,18,0)]:
    r=(w/f'arc-{l}').read_text()
    assert ' value '+str(a)+' ' in r and ' cert '+str(3*a-b) in r
    if l:assert f'T {l} n6 {n} ' in r
    row('arc'+str(l),m,0,0,n,0,0,l,-1 if l else 1,0,a,b)
for m,h in [(122,9),(80,11),(24,15),(6,10)]:
    row('zero-scale',m,0,0,0,0,0,0,1,0,h,0)
assert total[:8]==[0]*7+[-264]
row('other pure',264,0,0,0,0,0,0,0,1,3,0)
assert total==[0]*8+[-4883,108]
print('sum',*total,'degree <=',total[-1]-3*total[-2])
assert total[-1]-3*total[-2]==13829+555+373==14757

# After saturation and the independent ordinary-pole check the displayed
# determinant orders are exact. The 87 corrections reduce existing poles.
assert sum(poles)==18552
print('raw h degree',sum(poles),'adjusted determinant degree',-total[-2])
