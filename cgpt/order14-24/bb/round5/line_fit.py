"""Fit three projected inverse coordinates, streaming complete degree-612 samples.
A fit is a proposal until a global identity or a degree bound proves completeness.
"""
import argparse,json,os
from pathlib import Path
parser=argparse.ArgumentParser()
parser.add_argument('--prime',type=int,default=1000000007);parser.add_argument('--count',type=int,required=True)
parser.add_argument('--out',type=Path,required=True);parser.add_argument('files',nargs='+',type=Path)
args=parser.parse_args();os.environ['P']=str(args.prime)
from interpolation import fit,np
names=['linear_combination','X610','X611']
rows=[[] for _ in range(4)];seen=set()
for file in args.files:
    for line in file.open():
        fields=list(map(int,line.split()))
        if len(fields)!=613:raise ValueError(f'incomplete sample in {file}')
        x,*coords=fields
        if not 0<=x<args.prime or x in seen:raise ValueError('repeated base residue')
        seen.add(x)
        val=0
        for c in coords:
            if not 0<=c<args.prime:raise ValueError('invalid field coefficient')
            val=(131*val+c)%args.prime
        for row,v in zip(rows,[x,val,*coords[-2:]]):row.append(v)
assert len(seen)>=args.count+32 and args.count>=4
data=np.array(rows,dtype=np.uint64)
out={k:fit(data[0],v,args.count) for k,v in zip(names,data[1:])}
if not all(out.values()):raise SystemExit('INCOMPLETE: proposed degrees disagree on the held-out fibres')
args.out.write_text(json.dumps(dict(prime=args.prime,used=args.count,checked=len(seen),fits=out),separators=(',',':'))+'\n')
print('[M] projected fits with',len(seen)-args.count,'holdouts; numerator and denominator degrees',[(len(f)-1,len(g)-1) for f,g in out.values()])
