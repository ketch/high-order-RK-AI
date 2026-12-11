# checker A: exact (over Q) cross-check of the exclusions: I + <extra> saturated by the nonzero product is <1>
import sys
for name, non in [("kindA2_Ia", "u"), ("kindA2_IIa", "a*u*(a-1)"), ("kindB_br1", "k*s*(k-1)"), ("kindB_br2", "k*s*(k-1)")]:
    lines = [l for l in open("calib/%s.sys" % name) if l.strip() and not l.strip().startswith('#')]
    vn = lines[0].split(':', 1)[1].split()
    eqs, ex = [], []
    for l in lines[1:]:
        nm, e = l.split(':', 1)
        (ex if nm.strip().startswith('extra') else eqs).append((nm.strip(), e.strip()))
    with open("excl_%s.sing" % name, "w") as fh:
        fh.write('LIB "elim.lib"; option(redSB);\nring r=0,(%s),dp;\nideal I=%s;\n' % (','.join(vn), ',\n'.join(e for _, e in eqs)))
        fh.write('ideal G=std(I); "%s over Q: affine vdim", vdim(G), "radical vdim", vdim(std(radical(G)));\n' % name)
        fh.write('ideal Gs=std(sat(G,ideal(%s))); "  admissible part: vdim", vdim(Gs);\n' % non)
        for nm, e in ex:
            fh.write('"  %s: I : nonzero^inf + <extra> =", std(Gs+ideal(%s));\n' % (nm, e))
        fh.write('quit;\n')
