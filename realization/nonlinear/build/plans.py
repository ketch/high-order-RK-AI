"""Stage counts and construction of whole methods. See NOTES.md, Section 6."""
from nl import *
import json,os,glob
HERE=os.path.dirname(os.path.abspath(__file__))
def load():
    T={}
    for f in glob.glob(os.path.join(HERE,'sequences_*.jsonl')):
        for l in open(f):
            r=json.loads(l); k=(r['q'],r['reuse'],r['K']); r['seq']=[tuple(m) for m in r['seq']]
            if k not in T or (r['added'],-r['seq'][-1][2])<(T[k]['added'],-T[k]['seq'][-1][2]): T[k]=r
    return T
def first_part(plan,seed,cap=700):
    """plan: list of (q,K,seq,m,pre): generations. Returns the NL object and the list of good stages"""
    s=NL(cap,seed); good=[0]
    for q,K,seq,m,pre in plan:
        s.spaces(q,K); s.run(seq[:-1]); assert seq[-1][0]=='F'; good=[0]+finish_dense(s,K,m,False,pre)
    return s,good
def second_part(e,seq,I,pre,cap=400):
    def f(psi,seed,nodes):
        s=NL(cap,seed); s.linear=True; s.q=-1; s.UR={j:null(s.table(j)[0]) for j in range(0,e+2)}; s.UG=dict(s.UR); s.first_node=(1-nodes[-1])%P
        if e: s.run(seq[:-1]); r=finish_second(s,e,psi(2*e+3),I,pre)
        else: r=np.array([psi(1)[0]],dtype=DT)
        return s.matrix(),s.c,s.z,r,e
    return f
def build(plan,n,e,seq,I,pre,seeds=range(1000)):
    bad={}
    for sd in seeds:
        try: s,good=first_part(plan,sd); break
        except Fail as x: bad[str(x)]=bad.get(str(x),0)+1
    else: raise Exception(("first part",bad))
    assert plan[-1][1]==n-1; bad={}
    for sd in seeds:
        try: return endpoint(s,n,good,I,second_part(e,seq,I,pre),sd)+(s.n,len(good))
        except Fail as x: bad[str(x)]=bad.get(str(x),0)+1
    raise Exception(("second part",bad))
ALSO=()                                                  # rational.py: small parameters often give zero denominators; such choices are counted and skipped
def attempt(f,seeds):
    bad={}
    for sd in seeds:
        try: return f(sd),sd
        except (Fail,)+ALSO as x: bad[str(x)]=bad.get(str(x),0)+1
    return None,bad
def dense_plan(n,T,D,verbose=False,seeds=range(25)):
    """plan for first_part from dense_plans.json, with the numbers m of reusable stages recorded there"""
    plan=[]; gens=D[str(n)][2]
    for q,K in gens:
        if q==1: plan.append((1,1,[('F',1,1,0)],0,0)); continue
        m=D[str(K+1)][1]; m0=D[str(q)][1] if q>1 else 0; seq=T[q,m0,K]['seq']; w,a=seq[-1][2:]
        for pre in ((0,) if q==K else (1,0) if a else (0,)):
            P1=plan+[(q,K,seq,m,pre)]; r,sd=attempt(lambda s:first_part(P1,s),seeds)
            if r: break
            if verbose: print("   plan",q,K,m,pre,sd)
        else: raise Exception("no plan")
        plan=P1
    return plan
def method(p,T,D,seeds=range(60),verbose=False):
    """A,b for order p, and a description"""
    n=(p-1)//2; e=p-n-2; plan=dense_plan(n,T,D,verbose) if n>1 else []
    (s,good),sd=attempt(lambda x:first_part(plan,x),seeds) if n>1 else ((NL(20,0),[0]),0)
    seq=T[0,0,e]['seq'] if e else []; w,a=seq[-1][2:] if e else (0,0)
    opts=[(I,pre) for I in range(max((w-1)//2,0),-1,-1) for pre in ((0,1) if a else (0,)) if I==0 or w-pre>=2*I+1]
    for I,pre in opts:
        if n+1-I<len(good): continue
        r,sd2=attempt(lambda x:endpoint(s,n,good,I,second_part(e,seq,I,pre),x),seeds)
        if r: A,b,pp=r; assert pp==p; return A,b,dict(p=p,n=n,e=e,dense=s.n,reused=len(good),I=I,pool=n+1-I-len(good),second=len(A)-s.n-(n+1-I-len(good)),stages=len(A),seeds=(sd,sd2),gens=D[str(n)][2] if n>1 else [])
        if verbose: print("   endpoint",I,pre,sd2)
    raise Exception("no method")
