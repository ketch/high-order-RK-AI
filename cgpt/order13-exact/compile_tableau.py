"""Compile the rational reconstruction and equations into a portable text file."""
from pathlib import Path
from fractions import Fraction
import importlib.util
import sys
import types
from reduction import build, NAMES, FULL

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'order12-exact'))
import build_circuit as graph


def trace_halves():
    # Load the verified half constructor with exact expression registers as scalars.
    backend = types.ModuleType('ball')
    def scalar(x):
        return graph.expr(x)
    backend.Q,backend.solve = scalar,graph.solve
    backend.B,backend.D = graph.Expr,type('UnusedGradient',(),{})
    # The source asks whether a term is identically the constant zero.
    graph.Expr.m = property(lambda e: int(e.constant != 0))
    graph.Expr.r = 0
    spec = importlib.util.spec_from_file_location('order13_halves',ROOT/'realization/checks/order13_nonlinear/halves.py')
    module = importlib.util.module_from_spec(spec)
    previous = sys.modules.get('ball')
    sys.modules['ball'] = backend
    try:
        spec.loader.exec_module(module)
    finally:
        if previous is None:
            del sys.modules['ball']
        else:
            sys.modules['ball'] = previous
    return module


def starting_nodes():
    c = [Fraction(0)]*22
    for line in (ROOT/'search/solutions/s22_p13_realization_first.txt').read_text().splitlines():
        if line.startswith('a '):
            _,i,j,v=line.split()
            c[int(i)-1] += Fraction(v)
    return [c[3],c[5],c[7],c[9],c[10],1-c[16],1-c[13]]


def main():
    H = trace_halves()
    centers = starting_nodes()
    args = [graph.Expr(('input',name),float(x)) for name,x in zip(NAMES,centers)]
    equations,full,A,b,c = build(H,args,True)
    outputs = [(f'eq{i+1}',v) for i,v in enumerate(equations)]+list(zip(FULL,full))
    outputs += [(f'c{i+1}',v) for i,v in enumerate(c)]
    outputs += [(f'a{i+1}_{j+1}',v) for i,row in enumerate(A) for j,v in enumerate(row)]
    outputs += [(f'b{i+1}',v) for i,v in enumerate(b)]
    used = {v.id for _,v in outputs}
    for v in reversed(graph.nodes):
        if v.id in used and v.key[0] in ('+','-','*','/'):
            used.update(v.key[1:])
    index = {j:i for i,j in enumerate(sorted(used))}
    lines = ['# Exact RK(22,13) coefficients. Registers numbered from zero.',
             '# Select the unique simultaneous zero of eq1 through eq7 in the product of the open root intervals.',
             '# Each const/input/arithmetic line allocates one register. out lines name registers.',
             '# aI_J below the diagonal, zero on/above the diagonal, weights bI, nodes cI. Indices start at 1.']
    # Dyadic endpoints let the certificate use the exact box written here.
    scale = 1 << 278
    for name,v in zip(NAMES,centers):
        j = (v*scale).__floor__()
        lines.append(f'root {name} {Fraction(j-1,scale)} {Fraction(j+1,scale)}')
    for j in sorted(used):
        op,*op_args = graph.nodes[j].key
        if op in ('+','-','*','/'):
            op_args = [index[k] for k in op_args]
        lines.append(' '.join(map(str,[op,*op_args])))
    lines.extend(f'out {key} {index[v.id]}' for key,v in outputs)
    (HERE/'rk13_22_exact.txt').write_text('\n'.join(lines)+'\n')
    print('registers',len(used),'coefficients',sum(map(len,A))+len(b))


if __name__=='__main__':
    main()
