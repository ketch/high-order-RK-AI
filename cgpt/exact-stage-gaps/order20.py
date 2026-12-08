"""Lengthen the isolated five-stage chain to six stages and join to dense order ten."""
from order18 import Q,F,sqrt,enclose,right,rigorous_join,write,out,nonzero,power,ball
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,json
def run():
    raw=list(map(F,json.loads(next((out.parents[1]/'realization/moderate/explicit17to21/data').glob('s19_44_*.json')).read_text())['marks']))
    ys=[F(round(10**15*m/raw[0]),10**15) for m in raw[1:]]
    with TemporaryDirectory() as temp:
        tmp=Path(temp)/'exact.json'
        subprocess.run([sys.executable,'-B',str(out/'dense10.py'),str(tmp),*map(str,ys)],check=True)
        mats=json.loads(tmp.read_text())
    theta=sqrt(Q(3))+sqrt((7+2*sqrt(Q(7)))/21)
    def decode(coeffs):
        value=Q(0)
        for c in reversed(coeffs):value=value*theta+Q(c)
        return value
    A,B=[[[decode(v) for v in r] for r in M] for M in mats]
    marks,d,detail=enclose(19,[1]+ys,extra_node=-10**6)
    phys=[Q(0)]+marks
    S,rho,H=right(detail,d,phys)
    A,b=rigorous_join(A,[(1,15)]+list(zip(ys,[23,24,25])),B,S,rho,H,phys,marks[0],d,9,8)
    defect=21*sum((v*power(sum(r,Q(0)),20) for v,r in zip(b,A)),Q(0))-1
    assert len(b)==49 and nonzero(defect)
    print('Order 20, 26 predictor + 23 adjoint = 49 stages; order-21 bush defect',ball.show(defect))
    write(out/'s49-p20.txt',A,b,20)
if __name__=='__main__':run()
