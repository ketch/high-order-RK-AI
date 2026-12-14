"""Second irreducibility proof of the large rational discriminant factors."""
from critical import records,sp,Path,sys
from interpolation import factors
for e,h in records(Path(sys.argv[1])):
    d=len(h)-1
    if d<=70:continue
    possible=set(range(d+1))
    for p in map(int,sp.primerange(1009,2500)):
        if not h[-1]%p:continue
        fac=factors([v%p for v in h],p)
        if any(m!=1 for f,m in fac):continue
        dims=sorted(len(f)-1 for f,m in fac)
        deg={0}
        for n in dims:deg|={k+n for k in deg}
        if possible<=deg:continue
        possible &= deg
        print('discriminant orbit',d,'prime',p,'degrees',dims,'possible proper degrees',len(possible)-2,flush=True)
        if len(possible)==2:break
    assert possible=={0,d}
