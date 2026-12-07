"""Collects the logs into the tables of NOTES.md and asserts that no count is below a lower bound.  python3 table.py"""
import re
def get(f,pat):
    d={}
    for l in open(f):
        m=re.match(pat,l)
        if m: d[int(m[1])]=tuple(map(int,m.groups()[1:]))
    return d
L=get('sdirk_linear_table.log',r'p (\d+) .*optimal (\d+)  rational (\d+)'); M=get('sdirk_matched.log',r'p (\d+) .*nodes: (\d+) stages.*rational: (\d+)')
N=get('sdirk_nonlinear_small.log',r'p (\d+) .*algebraic (\d+) .*rational (\d+)'); N.update(get('sdirk_nonlinear_table.log',r'p (\d+) .*algebraic (\d+) .*rational (\d+)'))
DL=get('dbuild.log',r'p (\d+) stages (\d+)'); DM=get('mbuild.log',r'p (\d+) stages (\d+)'); DN=get('dnl_small.log',r'p (\d+) stages (\d+)'); DN.update(get('dnl.log',r'p (\d+) stages (\d+)'))
Zs=dict(zip(range(1,21),[1,1,2,3,5,7,9,11,13,17,20,23,26,30,34,38,43,48,54,59])); Zd=dict(zip(range(1,21),[1,1,2,3,4,5,7,8,10,12,14,15,18,21,24,27,30,34,38,42]))
Zsl=dict(zip(range(1,21),[1,1,2,3,5,7,9,11,13,15,18,21,25,28,32,36,41,45,50,55])); Zdl=dict(zip(range(1,21),[1,1,2,3,4,5,7,8,10,11,13,15,18,19,21,22,24,25,27,29]))
ex={3:3,4:4,5:6,6:7,7:9,8:11,9:13,10:15,11:17}; exn={p:n for p,n in zip(list(range(3,25))+[26,28,30,32,40],[3,4,6,8,10,12,15,17,20,22,26,29,34,37,41,45,50,55,61,65,71,76,87,99,111,124,180])}
for p in range(12,41): q=p//2; ex[p]=5*q-11 if p%2==0 else 5*q-8
inv=lambda p:(lambda q:q*(q+1)//2 if p%2==0 else (q*q+1)//2)((p+1)//2)
print("SDIRK\n| p | lower bound, invertible diagonal | midpoint extrapolation | linear | linear, rational | nonlinear | nonlinear, rational | Zhang lower | Zhang upper |\n|"+"---|"*9)
for p in range(4,41):
    a=min(L[p][0],M[p][0]); b=min(L[p][1],M[p][1]); q=(p+1)//2; assert min(a,b)>=max(inv(p),Zsl.get(p,0)) and min(N[p])>=inv(p)
    print("|",p,"|",inv(p),"|",q*(q+1)//2,"|",a,"|",b,"|",N[p][0],"|",N[p][1],"|",Zsl.get(p,''),"|",Zs.get(p,''),"|")
print("DIRK\n| p | linear | nonlinear | explicit, nonlinear (nonlinear/build) | explicit lower bound | Zhang DIRK lower | Zhang DIRK upper |\n|"+"---|"*7)
for p in range(4,41):
    a=min(DL[p][0],DM.get(p,(999,))[0]); assert a>=Zdl.get(p,0) and DN[p][0]>=Zdl.get(p,0); print("|",p,"|",a,"|",DN[p][0],"|",exn.get(p,''),"|",ex[p],"|",Zdl.get(p,''),"|",Zd.get(p,''),"|")
