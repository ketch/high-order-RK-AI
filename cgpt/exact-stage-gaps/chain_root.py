"""Interval certificate for the degree-eight adjoint chain equations."""
import json
from certify import ball, dot, J, ft, tx, F, out

def solve(M, b):
    return [r[0] for r in ball.solve(M, [[v] for v in b])]

def subtract(v, weights, polys):
    return [a-sum(w*p[i] for w,p in zip(weights,polys) if i<len(p)) for i,a in enumerate(v)]

def enclose(p,ratios=None,extra_node=None):
    n={18:40,19:44,21:53}[p]
    data=json.loads(next((out.parents[1]/'realization/moderate/explicit17to21/data').glob(f's{p}_{n}_*.json')).read_text())
    marks=list(map(F,data['marks']))
    initial=list(map(ball.Q,[data['D'],data['d'],data['marks'][0],*data['x']]))
    if extra_node is not None:initial.append(ball.Q(extra_node))
    normalized=[m/marks[0] for m in marks] if ratios is None else ratios
    def full(v,detail=False):
        D,d,a,*nodes=v
        poly=[ball.Q(1)]
        for m in [0]+[a*r for r in normalized]: poly=tx(poly,1-m)
        scale=1/d
        top=[]
        for k in range(20):
            top.append(sum(c/F(j+k+1) for j,c in enumerate(poly))*(-1)**(len(marks)+1)*scale)
            scale=scale/d
        fs=[top]
        for x in reversed(nodes):fs.insert(0,ft(fs[0],x))
        f=lambda i,b:dot(fs[i],b)
        g=lambda i,b:f(i,J(b))
        ve=[0,1,0,-2*(D+1),2*(D+1),-3*(D+1)/5]
        om=J(ve); u=J(om); b1=J(u)
        X=f(0,tx(u,0))/f(0,u); b2=tx(u,X)
        z=-g(2,b2)/f(1,b2)
        forms=[lambda b:f(0,b),lambda b:g(1,b),lambda b:g(2,b)+z*f(1,b)]
        so=tx(om,0); s2=tx(so,0); pol=[so,om,u]
        c=solve([[h(t) for t in pol] for h in forms],[h(s2) for h in forms])
        b3=subtract(s2,c,pol)
        def adj(i,bs):
            w=solve([[f(k,b) for k in range(1,i)] for b in bs],[-g(i,b) for b in bs])
            return lambda b:g(i,b)+sum(w[k-1]*f(k,b) for k in range(1,i))
        forms.extend([adj(3,[b1,b3]),adj(4,[b1,b2,b3])])
        mon=[[0]*k+[1] for k in range(1,6)]
        w=solve([[h(t) for t in mon[:4]] for h in forms[:4]],[h(mon[4]) for h in forms[:4]])
        b4=subtract(mon[4],w,mon[:4])
        if detail:return D,nodes,fs,ve,om,u,X,c,[b1,b2,b3,b4]
        return [f(0,b1),g(1,b1),f(1,b1),g(2,b1),forms[3](b2),forms[4](b4)]
    # Independent minor shared by the three recorded solutions. The
    # Krawczyk inclusion below verifies this choice for each input.
    cols=(1,2,4,5,6,7)
    def unpack(v):
        fullv=initial[:]
        for j,t in zip(cols,v):fullv[j]=t
        return fullv
    equations=lambda v:full(unpack(v))
    print("Free coordinate indices",cols)
    center=[initial[j] for j in cols]
    if extra_node is not None:center=ball.newton(equations,center,12)
    box=ball.krawczyk(equations,center,ball.Q('1e-90').mag())
    v=unpack(box)
    return [v[2]*r for r in normalized],v[1],full(v,True)

if __name__=='__main__':
    import sys
    enclose(int(sys.argv[1]))
