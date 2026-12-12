"""Export the order-18 interval certificate with a uniform absolute error bound."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'certify-18-19'))
import certify

def main(output):
    A,b = certify.run(18)
    unit = 1 << certify.P
    digits = 180
    scale = 10**digits
    with Path(output).open('w') as fp:
        fp.write('# Algebraic order-18 seed, absolute decimal error below 1e-179.\n')
        for i,row in enumerate([*A,b]):
            for j,v in enumerate(row):
                v = certify.val(v)
                num = ((v.a+v.b)*scale)//(2*unit)
                # Integer inequalities also include truncation of the midpoint.
                assert max(abs(v.a*scale-num*unit),abs(v.b*scale-num*unit)) < 10*unit
                key = f'a {i+1} {j+1}' if i<len(A) else f'b {j+1}'
                fp.write(f'{key} {num}e-{digits}\n')

if __name__ == '__main__':
    main(sys.argv[1])
