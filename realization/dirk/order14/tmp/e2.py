from ch import *
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
r=lambda: random.randrange(1,P)
U=start(); nodes=[]
def mv(j,ka,x,tag=''):
    global U
    nu,fr=functional(U,j,ka,x); assert nu is not None,(j,'no functional')
    V=apply(U,j,nu); u=[i for i in range(1,8) if len(V[i])<len(U[i])]; U=V; nodes.append((x,ka))
    print(f'order {j} {tag} free {fr} useful {u} dims {dims(U)}')
def show(rt): 
    old={0:'zero'}; old.update({n[0]:f'old{i+1}' for i,n in enumerate(nodes)})
    return [(old.get(a,'new' if not isinstance(a,str) else a),m) for a,m in rt] if rt!='ZERO' else rt
def pick(j,ka,tag,tries=40):
    for k in range(tries):
        q=r() if ka is None else ka
        rt=roots(detpoly(U,j,'x',q))
        if k==0 or ka is not None: print(tag,'roots',show(rt))
        if rt=='ZERO': return q,r()
        c=[a for a,m in rt if isinstance(a,int) and a not in [0]+[n[0] for n in nodes]]
        if c: return q,random.choice(c)
        if ka is not None: return None
    return None
x1=r(); mv(2,x1*inv(2)%P,x1)
mv(3,r(),r())
def go(j,ka,tag):
    k=pick(j,ka,tag)
    if k is None: print('no new rational root at',tag); sys.exit()
    mv(j,k[0],k[1],tag)
go(4,None,'stage3'); go(5,0,'stage4 expl'); go(5,None,'stage5 {4,5}'); go(6,0,'stage6 expl'); go(6,None,'stage7'); go(7,0,'stage8 expl'); go(7,None,'stage9')
