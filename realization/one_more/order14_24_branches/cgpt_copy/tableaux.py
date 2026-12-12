"""Check the cut identities on all supplied positive controls, at both ends."""
from pathlib import Path
from math import factorial
import sys, random
import mpmath as mp
from certificate import geometric_minors

ROOT=Path(__file__).resolve().parents[2]
mp.mp.dps=100

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def read(file,s):
    zero=mp.mpf(0); A=[[zero]*s for _ in range(s)]; b=[zero]*s
    for line in file.read_text().splitlines():
        w=line.split()
        if not w:continue
        if w[0]=='a':A[int(w[1])-1][int(w[2])-1]=mp.mpf(w[3])
        if w[0]=='b':b[int(w[1])-1]=mp.mpf(w[2])
    return A,b

def run(A,b,q,p=0):
    s=len(b)
    red=(lambda a:a%p) if p else (lambda a:a)
    zero=(lambda a:a%p==0) if p else (lambda a:abs(a)<mp.mpf('1e-34'))
    inv=(lambda a:pow(a%p,-1,p)) if p else (lambda a:1/mp.mpf(a))
    rat=lambda a,b:red(a*inv(b))
    def basis(rows):
        B={}
        for row in rows:
            v=list(row)
            for i in range(s):
                if zero(v[i]):
                    v[i]=0
                elif i in B:
                    a=v[i]
                    v=[red(x-a*y) for x,y in zip(v,B[i])]
                else:
                    z=inv(v[i]); B[i]=[red(x*z) for x in v];break
        return B
    def side(a,c,eta):
        G={}
        F={}; w=eta[:]; powcols=[w]
        for k in range(q+1):
            E=basis([v+[0]*(k+1) for v in F.values()]+
                    [v+[int(i==j) for i in range(k+1)] for j,v in enumerate(powcols)])
            G[k]=(F,E)
            if k==q:break
            cw=[red(x*y) for x,y in zip(c,w)]
            aop=lambda v:[red(dot(row,v)) for row in a]
            cop=lambda v:[red(x*y) for x,y in zip(c,v)]
            F=basis(list(F.values())+[aop(v) for v in F.values()]+[cop(v) for v in F.values()]+
                    [[red(x-y*inv(k+1)) for x,y in zip(aop(w),cw)]])
            w=cw;powcols.append(w)
        return G
    c=[red(sum(r)) for r in A]
    assert all(zero(dot(b,col)-w*(1-x)) for col,w,x in zip(zip(*A),b,c))
    at=[list(r[::-1]) for r in list(zip(*A))[::-1]]
    ends=[(A,c,[1]*s),(at,[red(1-x) for x in c[::-1]],b[::-1])]
    G=[side(*e) for e in ends]
    for i in (0,1):
        F,E=G[i][q]; other=G[1-i]
        tight=len(E)+len(other[q-1][0])==s and len(other[q][1])+len(G[i][q-1][0])==s
        print(" left" if i==0 else " right","d_(q-2)..d_q =",[len(G[i][k][0]) for k in range(q-2,q+1)],
              "tight =",tight)
        def tail(k,cut):return sum(j>=cut for j in G[i][k][1])
        if tight:
            for cut in range(1,s):
                for k,l in ((q,q-1),(q-1,q)):
                    predicted=len(G[i][k][1])-cut+sum(j>=s-cut for j in other[l][0])
                    assert tail(k,cut)==predicted
        _,co,et=ends[1-i]
        # Every row--polynomial moment through degree q-1.
        count=0
        for v in E.values():
            column=v[:s];poly=v[s:]
            for j in range(1,q):
                actual=red(sum(a*pow(x,j)*h for a,x,h in zip(column[::-1],co,et)))
                exact=red(sum(t*rat(factorial(d)*factorial(j),factorial(d+j+1)) for d,t in enumerate(poly)))
                assert zero(actual-exact),(i,j,actual,exact)
                count+=1
        print("   tested paired basis moments",count,"T_q at middle cuts",[(t,tail(q,t)) for t in (s//2,s//2+1)])
        if s==19: assert tight
        if s==25:
            print("   T_7(15) dimension",tail(7,15))
            assert tail(7,15)==(3 if i==0 else 2)
            assert [len(G[i][k][0]) for k in (5,6,7)] == ([5,8,10] if i==0 else [5,7,9])
        if s==25 and i==1:
            # Solve for the right order-six row ending at stage 9.
            cc,eta=ends[i][1:]
            G6=G[i][6][0]
            rho=[0]*s;rho[8]=1
            for j in range(7,0,-1):
                rho[j]=-dot(G6[j][j+1:9],rho[j+1:9])
            assert all(zero(dot(v,rho)) for v in G6.values())
            m=[dot(rho,[h*x**j for x,h in zip(cc,eta)]) for j in range(7)]
            c4=cc[3]
            assert not zero(m[3])
            geom=[m[j]/(j*(j-1)) for j in range(3,7)]
            assert all(zero(a) for a in geometric_minors(geom))
            assert all(zero(y-c4*x) for x,y in zip(geom,geom[1:]))
            print("   I-alpha right stage-9 geometric moments verified, all four nonzero")
            # Polynomial parts of actual echelon tails, in increasing degree
            # starting at t. These three methods have a right F2 end.
            def tails(k,cut):
                return [v[s+1:] for j,v in G[i][k][1].items() if j>=cut]
            def contained(vec,span):
                # Extend coefficient tuples by zeros solely for the shared
                # row reducer, whose pivot loop scans s slots.
                padded=lambda v:list(v)+[0]*(s-len(v))
                return len(basis(list(map(padded,span))+[padded(vec)]))==len(basis(list(map(padded,span))))
            def J(v):return [0]+[a/(j+2) for j,a in enumerate(v)]
            def T(v):return [0]+v
            f,=tails(5,11)
            assert not zero(f[4])
            Q2=[f,T(f),T(T(f)),J(f),T(J(f)),J(J(f))]
            qrank=len(basis([v+[0]*(s-len(v)) for v in Q2]))
            if qrank==6 and tail(6,11)==3:assert tail(5,10)==1
            print('   right type-A tail has degree five; second-level rank',qrank,
                  'T_5(10) dimension',tail(5,10))
            h=[0,0,c4*c4/3,-c4/2,mp.mpf(1)/5]
            assert contained(h,tails(5,9))
            assert zero(cc[9]-cc[10])
            Sh=[f,T(f),J(f)]
            difference=[a-cc[9]*b for a,b in zip(T(h),h+[0])]
            assert contained(difference,Sh)
            assert contained(J(J(h)),tails(7,11))
            print("   right F2 tests verified on the stored end: h, (t-G)h, J^2 h")

def mod_control():
    folder=ROOT/'realization/one_more/order12'
    # The repository module runs an enumeration only when given arguments.
    sys.path.insert(0,str(folder))
    from exact_modp import field,check
    import build_exact as build
    p=127; F=field(p)
    K=build.Field(F(1),lambda a:(a.v if isinstance(a,F) else a%p)==0)
    ran=random.Random(1)
    for _ in range(400):
        q=[F(ran.randrange(2,p)) for _ in range(9)]
        try:A,b,_=build.build(K,F(104),F(66),F(17),q[0],q[1:5],q[5:]); break
        except (ZeroDivisionError,StopIteration,AssertionError):pass
    else:raise AssertionError("no positive control")
    A=[[a.v for a in r] for r in A]; b=[a.v for a in b]
    bad,cnt,_=check(A,b,p);assert sum(bad[:12])==0
    print("[M] order 12, 19 stages, F_127, word failures by length:",bad)
    run(A,b,6,p)

if __name__=='__main__':
    mod_control()
    folder=ROOT/'realization/one_more'
    for s,q,path in [(19,6,folder/'order12/methods/cat_s19_p12.txt')]+[
            (25,7,f) for f in [ROOT/'search/solutions'/('s25_p14_realization_%s.txt'%n) for n in ('medium','minerr','smallcoef')]]:
        print("[N]",path.name)
        run(*read(path,s),q)
