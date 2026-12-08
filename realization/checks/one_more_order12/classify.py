"""What are the end points of nonlinear_own.py?  For each line of the logs: distance of the closest pair of nodes (other than the three double nodes),
largest |b_i|, and the 14 equations measured in the two ways (basis = identity at stages 3..6; normalized by sum |b_i| y_i^2).
A small normalized residual with two nearly equal nodes is a degeneration (b_i -> infinity), not a solution.
Run: python3 classify.py search_0.log search_1.log | python3 classify.py limit"""
import sys,re
import numpy as np
import nonlinear_own as N
def info(p,k):
    y,B,M,A,b,c,Y=N.equations(p,k,True); n=np.linalg.norm(M,axis=0); r=B-(M/n)@np.linalg.lstsq(M/n,B,rcond=1e-13)[0]
    d,i,j=min((abs(float(c[i]-c[j])),i+1,j+1) for i in range(19) for j in range(i) if (i,j) not in N.PAIRS)
    return np.linalg.norm(N.resid(p,k)),np.linalg.norm(y),np.linalg.norm(r),d,(j,i),max(abs(float(q)) for q in b)
if sys.argv[1]=="limit":
    print("c9 -> 0 (= c1), other parameters fixed: normalized residual, |y19|, |rest of B|, node distance, pair, max|b|")
    for k,q in ((1,[.28541,.0972157,-.0347861,.322026]),(1,[.4,.07,.11,.25]),(0,[.4,1/15,1/9,.25])):
        for c9 in (1e-2,1e-4,1e-6,1e-9,1e-12): print(k,q,"c9 %.0e"%c9," %.2e %.2e %.2e %.1e %s %.1e"%info(q+[c9],k))
    sys.exit()
for k,f in enumerate(sys.argv[1:]):
    rows=[]; bad=0
    for l in open(f):
        m=re.search(r"([\d.e+-]+) status (\d) .*\[(.*)\] \|y19\|",l)
        if not m: continue
        p=[float(q.strip(" '")) for q in m[3].split(",")]
        try: rows.append((float(m[1]),int(m[2]),*info(p,k)))
        except (AssertionError,ZeroDivisionError): bad+=1; rows.append((float(m[1]),int(m[2]),np.nan,np.nan,np.nan,0.,"-",np.inf))
    print(f,"starts",len(rows),"; stopped by a tolerance:",sum(r[1]!=0 for r in rows),"; no tableau at the printed (6-digit) point:",bad)
    print("   logged   status | at the printed point: normalized  |y19|  |rest of B|  node distance  pair  max|b|")
    for r in sorted(rows,key=lambda r:r[0]): print("   %.2e %d | %.2e %.2e %.2e %.1e %s %.1e"%r)
    for t in (1e-5,1e-4,1e-3,1e-2):
        q=[r[0] for r in rows if r[5]>t]; print("   end points with all node distances > %.0e: %d, smallest logged residual %s"%(t,len(q),"%.2e"%min(q) if q else "-"))
