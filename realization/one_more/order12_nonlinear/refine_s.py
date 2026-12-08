import sys
from search_I1 import *
def refine(s,it=12):
    z=np.array(s[:2]); o=track(*z,tuple(s[2:]));
    for _ in range(it):
        r=R(o[1],o[3]); J=np.zeros((2,2)); h=1e-5
        for j in range(2):
            y=z.copy();y[j]+=h;w=z.copy();w[j]-=h; a=track(*y,o);b=track(*w,o); J[:,j]=(R(a[1],a[3])-R(b[1],b[3]))/(2*h)
        d=-np.linalg.solve(J,r); z=z+d; o=track(*z,o)
        if np.abs(d).max()<1e-16: break
    return [float(v) for v in (z[0],z[1],o[0],o[1],o[2])],R(o[1],o[3]),J
if __name__=='__main__':
    for s in ([0.1712623432,1.9273480445,0.5090355651,0.4301110963,2.2038845354],[0.1712623432,0.5090355651,1.9273480445,0.4301110963,2.2038845352],[0.2435371057,0.6589142832,3.2221105818,0.4768427186,4.7069002971]):
        a,b,J=refine(s); print(a,b,np.linalg.svd(J)[1])
