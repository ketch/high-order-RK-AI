import sys, numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
out=sys.argv.pop()
exec(open('lowsearch.py').read().replace("if found<=2:","if found==1:\n            open(out,'w').write('# DIRK, %d stages, order %d, a11 fixed to %g (no zero row; c_1 != 0); numerical (scipy LM from random start, seed %d), residual 2-norm over all trees through order %d: %.1e\\n# zero rows: %s; lines: a i j value, b i value; c = A1\\n'%(s,p,a11,seed,p,n,zr)+''.join('a %d %d %.17g\\n'%(i+1,j+1,A[i,j]) for i in range(s) for j in range(i+1))+''.join('b %d %.17g\\n'%(i+1,b[i]) for i in range(s)))\n        if found<=2:"))
