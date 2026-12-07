"""Builds the matched joins found by msearch.py and tests them from the definition.  python3 mbuild.py [PMAX]"""
from msearch import *
def left_system(R,p,K,h,seed):
    VV=target(R,p,K); s=Sys(400,seed); s.first(0); U,_,_=initial(0,K,0,s.rnd); goal=lambda:[j for j in U if len(U[j]) and len(VV[j]) and mul(VV[j],U[j].T).any()]
    for m in h:
        m=tuple(m)
        if m[0]!='V': U,_=run(s,U,U,[m],K); continue
        for U2,_,mm,_,d in vmoves(U,VV,min(goal()),K,s.rnd,tuple(s.c)):
            if mm==m: (x,kap,o,nu),=d; s.stage(x,kap,o,nu); U=U2; break
        else: raise Fail("move %s not possible"%(m,))
    if goal(): raise Fail("goal not reached")
    return s
def build_matched(rec,seeds=range(1,400)):
    p,n,n1,n2,(KR,L),K,h,seed0=rec; T=sequences()
    def f(sd):
        R=linear_system(KR,T[0,KR]['seq'][:L],sd+500,False); s=left_system(R,p,K,h,sd); return join(s.matrix(),R.matrix(),p)
    return attempt(f,seeds)
if __name__=="__main__":
    best={}
    for l in open("mseq.jsonl"):
        r=json.loads(l)
        if r[0] not in best or r[1]<best[r[0]][1]: best[r[0]]=r
    for p,r in sorted(best.items()):
        if len(sys.argv)>1 and p>int(sys.argv[1]): continue
        (A,b),sd=build_matched(r); o=linear_order(A,b,p); assert o==p and len(A)==r[1]
        print("p %d stages %d (%d+%d), implicit %d, linear order %d, seed %d"%(p,len(A),r[2],r[3],(np.diag(A)!=0).sum(),o,sd),flush=True)
