"""Convert an msolve input file written by gen8.py with prime 0 (integer coefficients) to a Singular script that
computes a standard basis over Q (degrevlex) and prints whether it is {1}.  Usage: python3 ms2sing.py in.ms out.sing"""
import sys
lines = open(sys.argv[1]).read().strip().split('\n')
vars_ = lines[0].strip()
assert lines[1].strip() == '0', 'input must be written with prime 0'
polys = ''.join(lines[2:]).replace('\n', '')
with open(sys.argv[2], 'w') as f:
    f.write(f'ring r = 0, ({vars_}), dp;\n')
    f.write(f'ideal I = {polys};\n')
    f.write('int t = timer; ideal G = std(I);\n')
    f.write('print("size of standard basis: " + string(size(G)));\n')
    f.write('if (size(G) == 1 && G[1] == 1) { print("RESULT: standard basis over Q is {1} (no solutions over C)"); }\n')
    f.write('else { print("RESULT: standard basis over Q is not {1}"); }\n')
    f.write('print("seconds: " + string(timer - t));\nquit;\n')
