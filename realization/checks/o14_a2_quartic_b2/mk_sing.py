"""Make Singular scripts: std and lift of the eleven generators over a given field."""
import sys
field, tag, what = sys.argv[1], sys.argv[2], sys.argv[3]
gens = [l.strip() for l in open('gens11.txt') if l.strip()]
out = []
out.append('system("--ticks-per-sec",1000);')
out.append(f'ring R = {field},(q2,q3,q4,r2,r3,r4,w,G,H,u),dp;')
out.append('ideal I = ' + ',\n'.join(gens) + ';')
out.append('int t0 = timer;')
if what == 'std':
    out.append('ideal S = std(I); print("std size"); print(size(S)); print(S[1]);')
elif what == 'lift':
    out.append('matrix L = lift(I, ideal(1));')
    out.append('int i; for (i=1;i<=11;i++) { print(sprintf("cofactor %s deg %s terms %s", i, deg(L[i,1]), size(L[i,1]))); }')
    out.append('poly chk = 0; for (i=1;i<=11;i++) { chk = chk + I[i]*L[i,1]; } print("check identity:"); print(chk);')
    out.append(f'write(":w {tag}_cof.txt", L);')
out.append('print(sprintf("time ms %s", timer - t0)); print(sprintf("memory KB %s", memory(2) div 1024)); quit;')
open(f'{tag}.sing', 'w').write('\n'.join(out) + '\n')
