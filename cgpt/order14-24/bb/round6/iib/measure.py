"""Exploratory degrees of rational norms. No completeness conclusion."""
from interpolation import read,fit
import sys
v=read([sys.argv[1]])
x=v[0]
assert len(x)==len(set(x))
print('accepted fibres',len(x))
for tag,row in zip(['scale','D','z','f','u','W','opposite plane'],v[1:]):
    n=(len(row)-32)//2*2
    pair=fit(x,row,n)
    print(tag,[len(r)-1 for r in pair] if pair else 'no verified fit at '+str(n//2))
