"""Values of the six quantities for random hidden parameters, one linear solution: dimension of their (affine) span.   rel6.py q file index samples"""
import sys
from rank6 import *
def vals(A,b,p):
    n=len(b); K=np.zeros((1,n*(n-1)//2+n),dtype=np.int64); I=[(i,j) for i in range(n) for j in range(i)]; t,v,_,_=six(A,b,K,I,p); return t,v
if __name__=='__main__':
    q,ix,ns=int(sys.argv[1]),int(sys.argv[3]),int(sys.argv[4]); F=Fp(q,5); l=[l for l in open(sys.argv[2]) if l.startswith('SOL clean')][ix]; V=[]; print(l.split('|')[:2]); tr=0; why={}
    while len(V)<ns and tr<40*ns:
        tr+=1; T,i=complete(F,l,1)
        if T is None: why[i]=why.get(i,0)+1; continue
        A,b=ordinary(F,T)
        try: t,v=vals(A,b,q)
        except AssertionError as e: why[str(e)]=why.get(str(e),0)+1; continue
        V.append(v+[int(t[0][24]),int(t[1][24]),1])
    print('samples',len(V),'tries',tr,why); M=np.array(V); print('rank of six values',len(rr(M[:,:6].copy(),q)[1]),'with constant',len(rr(M[:,[0,1,2,3,4,5,8]].copy(),q)[1]),'with t_25 and constant',len(rr(M.copy(),q)[1]))
    R,pv=rr(M[:,:6].copy(),q); print('relations among the six (Q11,Q11c,Q12,Q12c,Q22,Q22c):',kernel(R,pv,6,q).tolist())
