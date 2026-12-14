"""Evaluate the exported circuits over Q or a specified prime field."""
from fractions import Fraction
from pathlib import Path
import argparse
import json
import sympy as sp

HERE = Path(__file__).resolve().parent

def read(name):
    return json.loads((HERE / name).read_text())

def scalar(x, p):
    r = Fraction(str(x))
    return r if not p else (r.numerator * pow(r.denominator, -1, p)) % p

def determinant(rows, p):
    m = [list(row) for row in rows]
    value = scalar(1, p)
    for i in range(len(m)):
        k = next((j for j in range(i, len(m)) if m[j][i]), None)
        if k is None:
            return 0
        if i != k:
            m[i], m[k] = m[k], m[i]
            value = -value
        pivot = m[i][i]
        value *= pivot
        if p: value %= p
        inverse = pow(pivot, -1, p) if p else 1 / pivot
        for j in range(i+1, len(m)):
            t = m[j][i] * inverse
            for k in range(i+1, len(m)):
                z = m[j][k] - t * m[i][k]
                m[j][k] = z % p if p else z
    return value

def circuit(system, inputs, p=0):
    values = []
    for op, *args in system['nodes']:
        if op == 'input': v = scalar(inputs[args[0]], p)
        elif op == 'constant': v = scalar(args[0], p)
        elif op == 'add': v = sum(values[j] for j in args)
        elif op == 'multiply':
            v = 1
            for j in args: v *= values[j]
        elif op == 'determinant': v = determinant([[values[j] for j in row] for row in args], p)
        else: raise ValueError(op)
        values.append(v % p if p else v)
    fails = [k for k, ids in system['zero'].items() if any(values[j] for j in ids)]
    fails += [k for k, ids in system['nonzero_groups'].items() if not any(values[j] for j in ids)]
    return fails, {k: [values[j] for j in ids] for k, ids in system['outputs'].items()}

def vec(name, v):
    return {name+str(i): x for i,x in enumerate(v,1)}

def chart(index, a, b, p):
    data = read('openings.json')[index]
    A,B = sp.symbols('a b')
    def ev(text):
        poly = sp.Poly(text.replace('^','**'), A,B, domain=sp.QQ)
        return sum(scalar(r,p)*a**i*b**j for (i,j),r in poly.terms())
    def get(key):
        return [(ev(x)%p if p else ev(x)) for x in data[key]]
    failed = any(get('zero')) or not all(get('nonzero'))
    return failed, dict(**vec('h',get('h')), **vec('q',get('q')))

def evaluate(number, candidate, p=0):
    data = read('branch%d.json'%number)
    w = scalar(candidate.get('w',0),p)
    physical, failures = [], []
    for side, node in [('left',w), ('right',1-w)]:
        params = candidate[side]
        bad, inputs = chart(params['index'],scalar(params['a'],p),scalar(params['b'],p),p)
        inputs.update(w=node,c=params['c'],**{'lambda':params['lambda']})
        failed, outputs = circuit(data['single'][params['flag']],inputs,p)
        if bad: failed.append('opening chart')
        failures.extend(side+' '+v for v in failed)
        physical.append(outputs['physical_quintic'])
    joint = dict(**vec('f',physical[0]), **vec('g',physical[1]), w=w)
    failed,_ = circuit(data['joint'],joint,p)
    return failures + ['pair '+v for v in failed]

if __name__=='__main__':
    cmd=argparse.ArgumentParser()
    cmd.add_argument('branch',type=int,choices=[2,3])
    cmd.add_argument('candidate',type=argparse.FileType('r'))
    cmd.add_argument('--prime',type=int,default=0)
    opts=cmd.parse_args()
    errors=evaluate(opts.branch,json.load(opts.candidate),opts.prime)
    print(errors if errors else 'all equations and open conditions hold')
    raise SystemExit(bool(errors))
