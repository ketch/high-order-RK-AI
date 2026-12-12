"""Two-block constructions for classical orders 39 and 40."""
from seed import *
from math import factorial

def unit(i,n):return [R(int(i==j)) for j in range(n)]
def lincomb(w,rows):return [dot(w,col) for col in zip(*rows)]
def padded(row,n):return row+[R(0)]*(n-len(row))
# Freeze every choice affecting the tableau, including QR ties on redundant rows.
CHART=[]
record_chart=False
def select(guess):
    if record_chart:
        indices=guess()
        CHART.append(indices)
        return indices
    return CHART.pop(0)

def piv(M,n):
    # Rows of M, returned in pivot order. The following square solve certifies the choice.
    ids=select(lambda:pick(M,n))
    assert len(ids)==len(set(ids))==n and all(0<=i<len(M) for i in ids)
    return ids
def kernel(M,n):
    if not M:return [unit(j,n) for j in range(n)]
    if len(M)>n:M=[M[i] for i in piv(M,n)]
    ids=piv(list(zip(*M)),len(M));free=[i for i in range(n) if i not in ids]
    mat=[[r[j] for j in ids] for r in M]
    if not free:solve1(mat,[R(1)]*len(ids));return []
    W=solve(mat,[[-r[j] for j in free] for r in M])
    out=[]
    for j,w in zip(free,zip(*W)):
        u=unit(j,n)
        for i,v in zip(ids,w):u[i]=v
        out.append(u)
    return out

class System:
    def __init__(self,work,reverse):
        A,b,c=seed(work);q=20;n=len(c);z=[R(1)]*n
        if reverse:
            A=[[A[n-1-j][n-1-i] for j in range(i)] for i in range(n)]
            c=[1-t for t in c[::-1]];z,b=b[::-1],z
        assert c[0].has0();c[0]=R(0)
        self.dead=set() if reverse else DEAD
        self.A=A+[b];self.z=z+[R(1)];self.c=c+[R(1)]
        self.rows=[(99,pows(R(0),32),[1/z[0]]),(q,pows(R(1),q),unit(n,n+1))]
        for k in range(q):
            self.rows.append((q-1-k,[R(Fraction(1,i+k+1)) for i in range(q-k)],[w*t**k for w,t in zip(b,c)]))
    def available(self,k):return [(f[:k+1],r) for o,f,r in self.rows if o>=k]
    def U(self,k):return kernel([f for f,r in self.available(k)],k+1)
    def express(self,k,targets):
        fs,rs=map(list,zip(*self.available(k)))
        if len(fs)>k+1:
            ids=piv(fs,k+1);fs=[fs[i] for i in ids];rs=[rs[i] for i in ids]
        M=list(zip(*fs));ids=piv(M,len(fs))
        W=solve([M[i] for i in ids],[[t[i] for t in targets] for i in ids]);out=[]
        for t,w in zip(targets,zip(*W)):
            assert all((dot(r,w)-v).has0() for r,v in zip(M,t))
            out.append(lincomb(w,[padded(r,len(self.c)) for r in rs]))
        return out
    def stage(self,x,k,f,previous=None,evaluation=False):
        x=R(x)
        if previous is None and not evaluation:g,v=self.express(k-1,[nJ(f),ns(f,x)])
        else:g,=self.express(k-1,[nJ(f)]);v=previous
        m=[R(0)]*len(self.c) if evaluation else [v_i/(x-y) if not v_i.is0() else R(0) for v_i,y in zip(v,self.c)]
        assert all(m[i].is0() for i in self.dead)
        z=f[0]+dot(m,self.z)
        self.A.append([u+dot(m[i+1:],[r[i] for r in self.A[i+1:]]) for i,u in enumerate(g)])
        self.z.append(z);self.c.append(x)
        row=[-t for t in m]+[R(1)]
        self.rows.append((k,f,row));return row
    def generic(self,seq):
        for i,k in enumerate(seq):
            x=R(Fraction(3+(37*i)%89,97));U=self.U(k-1)
            N=kernel([v for u in U for v in (J(u),mul(lin(x),u))],k+1)
            w=[R(Fraction(1+((17+i)*(j+1)**2+19*j)%101,97)) for j in range(len(N))]
            self.stage(x,k,lincomb(w,N))
    def prepare(self,x,k,opts,index):
        U=self.U(k-1);C=[[dot(u,f) for f in opts] for t in U for u in (J(t),mul(lin(x),t))]
        w=[R(1)]*len(opts);others=[j for j in range(len(opts)) if j!=index]
        assert len(others)>=len(C)
        if C:
            ids=[others[i] for i in piv([[r[j] for r in C] for j in others],len(C))]
            fixed=[j for j in range(len(w)) if j not in ids]
            sol=solve1([[r[j] for j in ids] for r in C],[-sum((r[j] for j in fixed),R(0)) for r in C])
            for i,v in zip(ids,sol):w[i]=v
        f=lincomb(w,opts);self.stage(x,k,f);return f
def prepnode(m):return R(Fraction(7+(31*m)%83,101))
def predictor(work,n,count):
    K=n-1; S=System(work,False)
    seq=[o for o in range(12,K) for _ in range(o-11)]
    S.generic(seq)
    h=len(S.U(K-1))+1
    nodes=[R(Fraction(2*i+1,2*count+1)) for i in range(count)]
    E=[pows(x,K) for x in nodes];ints=[nJ(pows(x,K+1)) for x in nodes]
    assert count>=h
    for m in range(h,0,-1):S.prepare(prepnode(m),K,ints[:m]+E[:m-1],m-1)
    idx=[0,47]
    for i,x in enumerate(nodes):
        if i==h:assert not S.U(K)
        idx.append(len(S.c));S.stage(x,K+1,pows(x,K+1),evaluation=True)
    H=S.express(K,[unit(j,K+1) for j in range(K+1)])
    for z in S.z:chk(z)
    A=[[t*S.z[j]/S.z[i] for j,t in enumerate(r)] for i,r in enumerate(S.A)]
    B=[[t*z for t,z in zip(r,S.z)] for r in H]
    print('Predictor stages, generic, preparations, marked evaluation stages:',len(A),len(seq),h,count,flush=True)
    return A,B,idx,nodes

def adjoint(work,e,I,marks,d):
    S=System(work,True)
    S.generic([o for o in range(12,e) for _ in range(o-11)])
    W=prod(*[[1-x,R(-1)] for x in marks])
    terminal=[sum((v*R(Fraction(1,j+k+1)) for k,v in enumerate(W)),R(0))/d**j for j in range(e+I+3)]
    psi=[terminal];xs=[R(Fraction(i,23)) for i in (3,5,8,12,15,18,21,10,16,11,7)[:I]]
    for x in xs[::-1]:psi.insert(0,ns(psi[0],x))
    fun=[psi[0]]+[nJ(v) for v in psi[1:]];prep=[]
    from pencil import choose
    h=len(S.U(e-1))
    assert I>=h,(I,h)
    for m in range(h,0,-1):
        opts=[v[:e+1] for v in fun[:m+1]+psi[1:m]]
        x,f=choose(S,e,opts,m,kernel,lincomb,piv,select)
        S.stage(x,e,f)
        prep.append(f)
    assert not S.U(e-1)
    S.stage(R(Fraction(61,103)),e,lincomb([R(1)]*(h+1),[fun[0][:e+1]]+prep))
    rho,=S.express(e,[psi[0][:e+1]])
    for i,x in enumerate(xs,1):
        if i>h:assert not S.U(e)
        rho=S.stage(x,e+1,psi[i][:e+2],previous=rho)
    H=S.express(e,[unit(i,e+1) for i in range(e+1)])
    for t in rho:chk(t)
    print('Adjoint stages, preparations, chain:',len(S.c),h,I,flush=True)
    return S,rho,H

def join(PA,PB,ms,marks,S,rho,H,a,d,e):
    # The previously checked Theorem E tableau assembly, with its own inputs.
    code=(root/'realization/certify30/cert2.py').read_text()
    body=code[code.index('def lcv(qq, V_)'):code.index("print('%s tableau:")]
    n0=len(PB); NG=len(marks);n1=len(PA);n2=len(S.c);n=n1+n2
    Ab,cb,zb=S.A,S.c,S.z; X2=[1-d*t for t in cb];Fr=Fraction
    for x in X2:
        for m in marks:chk(x-m)
    for i,x in enumerate(marks):
        for m in marks[:i]:chk(x-m)
    env=dict(globals(),**locals());exec(compile(body,'joined_tableau','exec'),env)
    return env['AA'],env['bb']

def build(work,p):
    n=19;e=p-n-2;I=e-10; count=n-1-I
    PA,PB,ms,nodes=predictor(work,n,count)
    a=R(Fraction(17,19));d=R(Fraction(23,25));marks=[R(0),a]+[a*x for x in nodes]
    assert len(marks)+I==n+1
    S,rho,H=adjoint(work,e,I,marks,d)
    A,b=join(PA,PB,ms,marks,S,rho,H,a,d,e)
    assert len(A)==len(b)=={39:172,40:180}[p]
    c=[sum(r,R(0)) for r in A];err=(p+1)*dot(b,[x**p for x in c])-1
    chk(err);print('Stages, exact order, next bush:',len(b),p,err.str(22),flush=True)
    assert all(len(r)==i for i,r in enumerate(A))
    out=work/f's{len(b)}_p{p}.txt'
    values=[];lines=[]
    for i,row in enumerate(A+[b]):
        for j,t in enumerate(row):
            key=f'b {j+1}' if i==len(b) else f'a {i+1} {j+1}'
            val=mid(t).str(225,False);v=R(val)
            values.append(abs(t-v)/(abs(v) if abs(v)>R(1) else R(1)))
            lines.append(f'{key} {val}')
    bound=biggest(values);print('Maximum scaled export error:',small(bound),flush=True)
    assert all(v<R('1e-200') for v in values)
    out.write_text(f'# Explicit classical order {p}, {len(b)} stages. Exact specification in cgpt/order39-40/README.md.\n# Every printed coefficient has error below 1e-200 times max(1,abs(printed value)).\n'+'\n'.join(lines)+'\n')
if __name__=='__main__':
    work=Path(sys.argv[1]); p=int(sys.argv[2])
    chart_name=f'chart{p}.json'
    record_chart=sys.argv[3:]==['--record-chart']
    if not record_chart:
        CHART=json.loads(Path(__file__).with_name(chart_name).read_text())
    setprec(6400);build(work,p)
    if record_chart:
        (work/chart_name).write_text(json.dumps(CHART)+'\n')
    else:
        assert not CHART
