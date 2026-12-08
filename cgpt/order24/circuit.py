"""Arithmetic-circuit encoding of exact elements of the Stepanov number field."""
from fractions import Fraction
import gzip
import json

class Circuit:
    def __init__(self):
        self.prime,self.theta=2147483579,2035304346
        self.residues=[]
        self.constants={}
        self.nodes = []
        self.index = {}
        self.zero = self.node(('K','0'))
        self.one = self.node(('K','1'))

    def node(self, key):
        if key not in self.index:
            op,*args=key
            if op=='K':
                v=0
                for coefficient in reversed(args):
                    f=Fraction(coefficient)
                    v=(v*self.theta+f.numerator*pow(f.denominator,-1,self.prime))%self.prime
            else:
                a,b=(self.residues[i] for i in args)
                if op=='+': v=a+b
                elif op=='-': v=a-b
                elif op=='*': v=a*b
                elif op=='/': v=a*pow(b,-1,self.prime)
            self.residues.append(v%self.prime)
            self.index[key] = len(self.nodes)
            self.nodes.append(key)
        return Value(self,self.index[key])

    def constant(self, x):
        if isinstance(x,Value):
            assert x.circuit is self
            return x
        if isinstance(x,(int,Fraction)):
            return self.node(('K',str(x)))
        if x not in self.constants:
            self.constants[x]=self.node(('K',*(str(c) for c in x.coefficients() or [0])))
        return self.constants[x]

    def dump(self,path,A,b):
        data = {'basis':'theta = sqrt(3) + sqrt((7 + 2*sqrt(7))/21)',
                'nodes':self.nodes, 'A':[[x.i for x in row[:i]] for i,row in enumerate(A)],
                'b':[x.i for x in b]}
        path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))

class Value:
    __slots__ = ('circuit','i')
    def __init__(self,circuit,i): self.circuit,self.i=circuit,i
    def __abs__(self): return int(self.circuit.residues[self.i]!=0)
    def __bool__(self): return self.i!=0
    def __add__(self,other):
        c=self.circuit
        v=c.constant(other)
        if not self: return v
        if not v: return self
        return c.node(('+',self.i,v.i))
    __radd__=__add__
    def __sub__(self,other):
        c=self.circuit
        v=c.constant(other)
        if not v: return self
        if self.i==v.i: return c.zero
        return c.node(('-',self.i,v.i))
    def __rsub__(self,other): return self.circuit.constant(other)-self
    def __neg__(self): return self.circuit.zero-self
    def __mul__(self,other):
        c=self.circuit
        v=c.constant(other)
        if not self or not v: return c.zero
        if self.i==1: return v
        if v.i==1: return self
        return c.node(('*',self.i,v.i))
    __rmul__=__mul__
    def __truediv__(self,other):
        c=self.circuit
        v=c.constant(other)
        assert v
        if not self or v.i==1: return self
        return c.node(('/',self.i,v.i))
    def __rtruediv__(self,other): return self.circuit.constant(other)/self
    def __pow__(self,k):
        assert k>=0
        if k==0: return self.circuit.one
        h=self**(k//2)
        return h*h*self if k%2 else h*h
