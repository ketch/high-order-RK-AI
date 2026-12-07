"""By-product: the systems for linear problems (admissible at k) found by search.py, tested from the definition with ../../quadratic/construct/tools.py,
and joined there (caterpillar conditions only). python3 linear_systems.py KMAX"""
from plans import *
sys.path.insert(0,os.path.join(HERE,'../../quadratic/construct')); import tools
T=load()
def system(k,seed0=0,node=None):
    def f(seed):
        s=NL(400,seed); s.linear=True; s.q=-1; s.UR={j:null(s.table(j)[0]) for j in range(0,k+2)}; s.UG=dict(s.UR); s.first_node=node; seq=T[0,0,k]['seq']; s.run(seq[:-1])
        while len(s.UR[k]): single(s,k)
        if 0 in s.z: raise Fail("z=0")
        z=np.array(s.z,dtype=np.int64); iz=np.array([pow(int(x),-1,P) for x in z],dtype=np.int64); return (s.matrix()*z%P)*iz[:,None]%P
    A,sd=attempt(f,range(seed0,seed0+60)); assert A is not None,sd; return A
if __name__=="__main__":
    assert P==tools.P; S={}
    for k in range(1,int(sys.argv[1])+1):
        S[k]=A=system(k); pr=tools.profile(A,k+1); assert pr[k]==(len(A),True) and not pr[k+1][1]; B=system(k,100); out=[]
        for a in ([k-1,k] if k>1 else [k]):
            M,b,K=tools.join(S[a],a,B,k); assert tools.check_order(M,b,K) and not tools.check_order(M,b,K+1); out.append((K+1,len(M),len(M)-len(S[a])-len(B)))
        print("k",k,"stages",len(A),"admissible at k, not at k+1; joined (order, stages, of them auxiliary):",out,flush=True)
