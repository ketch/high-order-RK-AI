"""Write the input of zero_section.c from the charfit array (.npy) and the fit's points JSON.
usage: python3 zero_section.py CHAR.npy POINTS.json PRIME > input.txt"""
import sys,json,numpy as np
a=np.load(sys.argv[1]);d=json.load(open(sys.argv[2]));p=int(sys.argv[3])
assert a.shape[0]==325 and d['p']==p
def trim(v):
    v=[int(x) for x in v]
    while v and v[-1]==0:v.pop()
    return v
print(p)
print('# shape',a.shape,file=sys.stderr)
for v in (trim(a[0]),trim(a[324]),trim(d['modulus'])):print(len(v),*v)
