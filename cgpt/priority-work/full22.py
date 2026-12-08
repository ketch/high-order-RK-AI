"""Certify predictor and adjoint about the same four algebraic marks."""
from predict22 import certify,base
import chain21 as chain
from join21 import build
from pathlib import Path
from iv import iv,I,krawczyk,newton
import json,tempfile,sys,subprocess
from fractions import Fraction as F
here=Path(__file__).resolve().parent
def main():
    L,B,marks=certify()
    source=json.loads((chain.p/'s22_56_d2_1.json').read_text())
    print('Enclosed predictor marks:',[chain.b.show(x) for x in marks])
    d0=F(source['d']); chain.nodes=[F(x)*d0 for x in source['x']]
    chain.ratios=marks
    C=chain.constants()
    def adjoint():
        v=[iv(d0),iv(source['marks'][0])]+[iv(x) for x in chain.nodes[1:]]
        f=lambda v:chain.equations(v,C)
        v=newton(f,v,3)
        verdict,V=krawczyk(f,v,iv('1e-90').mag());assert verdict=='PASSED'
        return chain.equations(V,C,True)
    adj=build(adjoint,marks,True)
    def enc(x):
        if isinstance(x,(list,tuple)):return [enc(y) for y in x]
        x=iv(x)
        return [x.a,x.b]
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'blocks.json'
        p.write_text(json.dumps(enc([adj,L,B,marks])))
        subprocess.run([sys.executable,'-B',str(here/'export22.py'),str(p)],check=True)
if __name__=='__main__':main()
