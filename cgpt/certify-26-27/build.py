from certificate import *
V=[ad.loadx(t) for t in pickle.load(open(here/f'tail{order}.pkl','rb'))]
top(initial())
assert chart_data()==json.loads((here/f'chart{tag}.json').read_text())
D=top(V,True)
S=System(opfile,ad.K)
def triple(n,nz,low,index,r=None):
    al=st[index][1]
    M=[]; rhs=[]
    for p in low:
        h=sh(p,al); M.append([-ap(n,shift(h)),ap(n,h)])
        rhs.append(-ap(nz,shift(p,2))+al*ap(n,shift(p,2)))
    s,pr=solve1(M,rhs); disc=s*s-4*pr; assert disc>0; rootdisc=disc.sqrt()
    be,ga=(s-rootdisc)/2,(s+rootdisc)/2
    if abs(scalar(ga-st[index+1][1]))<abs(scalar(be-st[index+1][1])): be,ga=ga,be
    q=comb((R(1),nz),(-ga,n)); r=ga+1 if r is None else r
    chk(r-ga)
    print('triple at',index+16,'discriminant',small(disc),'node ball distance',small(biggest([a-st[index+i][1] for i,a in enumerate([al,be,ga])])))
    return [(al,ns(q,be)),(be,q),(ga,comb((R(1),nz),(-r,n)))]
plan=triple(n1,z1,[u,b],0)+triple(n2,z2,F2,3)+[(y22,g22)]
plan+=triple(n3,z3,F22,7)+[(D['y26'],D['g26']),(D['y27'],D['g27'])]
plan+=triple(D['N'],D['Nz'],D['F'],12,D['rho'])
y3,y2,W3,W2,W1,f1=D['y3'],D['y2'],D['W3'],D['W2'],D['W1'],D['f1']
p=max(D['S2'],key=lambda p:abs(scalar(ap(W1,p))))
y1=ap(W1,shift(p))/ap(W1,p); W0=D['fl'][0]; y0=ap(W0,shift(f1))/ap(W0,f1)
plan += [(y3,W3),(y2,W2),(y1,W1),(y0,W0)]
use={7:S.R7[:],8:S.R8[:],9:S.R9[:],10:[S.e1],11:[S.e1]}
kernels={7:[u,b],8:[u,b,shift(u),J(u),J(b)],9:G+Q,10:[[R(0)]*i+[R(1)] for i in range(1,11)],11:[[R(0)]*i+[R(1)] for i in range(1,12)]}
use[12]=[S.e1]; kernels[12]=[[R(0)]*i+[R(1)] for i in range(1,13)]
for i,((y,f),(o,_,ref)) in enumerate(zip(plan,st)):
    # Recover the numerical representative from an affine slice of its span.
    div=max(ref,key=lambda z:abs(scalar(z)))
    ref=[t/abs(div) for t in ref]
    B=[r[1][:o+1] for r in use[o]]+[f[:o+1]]
    ix=cols(B); w=solve1([[r[k] for r in B] for k in ix],[ref[k] for k in ix]);chk(w[-1])
    f=mix(B,w)
    L=kernels[o-1]; err=[ap(f,p) for h in L for p in (J(h),sh(h,y))]
    assert all(x.has0() for x in err)
    new=S.stage(o,y,f,use[o-1])
    for j in use:
        if j<=o:
            use[j].append(new)
            if kernels[j]: kernels[j]=cut(kernels[j],[f])
    print('stage',16+i,'order',o,'distance to numerical node',small(abs(y-st[i][1])),'kernel dimensions',[len(t) for t in kernels.values()])
assert not kernels[11] and len(use[12])==7
fl=psi(V[0],V[1],D['xs'])
B=use[12][:]
rank([r[1][:13] for r in B]+[q[:13] for q in fl[1:7]])
rho=S.row(B,fl[0],12)
for i,x in enumerate(D['xs'],1):
    new=S.stage(13,x,fl[i][:14],B[:13],prev=rho);B.append(new);rho=new[2]
H=[S.row(B[:13],[R(int(i==k)) for i in range(13)],12) for k in range(13)]
A,bb=join(S,rho,H,V[0],[R(0),V[1]]+[V[1]*x for x in ad.ratios],([0,19,31,32,33,34] if order==26 else [0,25,37,38,39,40,41]),ad.PR[0],ad.PR[1],V[1],12,R(1))
ref=root/'realization/moderate/explicit8/methods'/('erk26_76_a.txt' if order==26 else 'erk27_83_a.txt')
print('scaled coefficient distance',small(compare(A,bb,ref)))
c=[sum(row,R(0)) for row in A]; fail=(order+1)*dot(bb,[x**order for x in c])-1;chk(fail); print('next quadrature defect',fail.str(13))
entries=[t for r in A+[bb] for t in r]
ratios=[abs((t-R(t.mid().str(125,False)))/t) for t in entries if not t.has0()]
print('largest relative rounding/enclosure error of nonzero exports',small(biggest(ratios)))
assert biggest(ratios)<R('1e-85')
def decimal(t):
    s='0' if t.has0() else t.mid().str(125,False)
    assert abs(t-R(s))<R('1e-88')
    return s
assert len(bb)==(76 if order==26 else 83)
output=here/f's{len(bb)}-p{order}.txt'
with output.with_suffix('.tmp').open('w') as out:
    for i,r in enumerate(A):out.writelines('a %d %d %s\n'%(i+1,j+1,decimal(t)) for j,t in enumerate(r))
    out.writelines('b %d %s\n'%(i+1,decimal(t)) for i,t in enumerate(bb))
output.with_suffix('.tmp').replace(output)
