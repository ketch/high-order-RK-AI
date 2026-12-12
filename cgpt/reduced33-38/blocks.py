"""Lossless temporary checkpoints of certified fixed-point balls and rational marks."""
import json
from fractions import Fraction
from types import SimpleNamespace
from method import ball


def encode(rows):
    return [[[v.m, v.r] for v in row] for row in rows]


def decode(rows):
    return [[ball.B(m,r) for m,r in row] for row in rows]


def save_predictor(path, block):
    A, marks, B = block
    path.write_text(json.dumps([ball.P, encode(A), [(str(y),i) for y,i in marks], encode(B)]))


def read_predictor(path):
    bits, A, marks, B = json.loads(path.read_text())
    assert bits == ball.P
    return decode(A), [(Fraction(y),i) for y,i in marks], decode(B)


def save_adjoint(path, block):
    system, rho, H = block
    path.write_text(json.dumps([ball.P, encode(system.A), encode([system.c, system.z, rho]), encode(H)]))


def read_adjoint(path):
    bits, A, rows, H = json.loads(path.read_text())
    assert bits == ball.P
    c,z,rho = decode(rows)
    return SimpleNamespace(n=len(c), c=c, z=z, A=decode(A)), rho, decode(H)
