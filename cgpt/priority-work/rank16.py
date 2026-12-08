"""Certified reachability, rank and support tests for the two-defect all-trees lemma."""
from trees16 import *
from iv import exact0

def rank_at_least(cols,n):
    # Midpoint-guided pivots. Every elimination uses an interval excluding zero.
    B=[list(map(iv,row)) for row in cols]
    for i in range(n):
        k,j=max(((k,j) for k in range(i,len(B)) for j in range(i,len(B[k]))),key=lambda p:B[p[0]][p[1]].mig())
        B[i],B[k]=B[k],B[i]
        for row in B:row[j],row[i]=row[i],row[j]
        pivot=B[i][i]; assert not pivot.has0()
        for row in B[i+1:]:
            f=row[i]/pivot
            for k in range(i+1,len(row)):row[k]=row[k]-f*B[i][k]
def defects(H,k):
    c=H.c
    def A(v):return [b.dot(r,v) for r in H.A]
    levels=[]; prev=[]
    for j in range(2,k+1):
        vals=[b.pw(x,j) for x in c]
        new=[[u-v[-1]/j for u,v in zip(A([v[-2] for v in vals]),vals)]]
        for r in prev:new.extend([A(r),[a*t for a,t in zip(c,r)]])
        levels+=new;prev=new
    return levels
def main():
    V,h=run();pre=prepare(V)
    ok,Hbox=krawczyk(lambda x:equations(pre,x),h,iv('1e-70').mag())
    assert ok=='PASSED'
    H,ro,eta,b1,vec=equations(pre,Hbox,True)
    xi,*params=V
    L=b.left_half(b.left_functionals(xi,*params[:6]),iv(F(1,3)))
    assert all(not val(v).has0() for v in H.zeta+L.zeta+eta)
    assert all(not (1-V[7]*r-l).has0() for r in H.c for l in L.c)
    rank_at_least(defects(L,6),7);rank_at_least(defects(L,7),10)
    rank_at_least(defects(H,7),9)
    rank_at_least([v[1:] for v in vec],5)
    # U6(left) = 0 and U7(right) = 0 are sufficient for all unbalanced word cuts.
    for S,j in [(L,6),(H,7)]:
        rank_at_least([[iv(t) for t in f[:j+1]] for o,r,f in S.rows if o>=j],j+1)
    assert all(exact0(r[i]) for o,r,f in L.rows if o>=7 for i in b.ZL)
    assert all(not x.has0() for x in eta)
    cL=[L.c[i] for i in b.WL]; cR=[1-V[7]*x for x in H.c]
    defect=17*sum(w*b.pw(t,16)[-1] for w,t in zip(b1+eta,cL+cR))-1
    assert not defect.has0()
    print('Left defect ranks >=7,10; right defect rank >=9; lift basis rank 5; support and all normalizations verified. Order-17 bush defect',b.show(defect))
if __name__=='__main__':main()
