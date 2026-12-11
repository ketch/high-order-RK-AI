"""b1_gb_verify.py : writes b1_gb_verify.sing, Singular's final test of modStd for the reconstructed
basis G of J = homog(I'): leading monomials equal those modulo a prime of gbp/, J contained in <G>,
system("verifyGB", G).  For homogeneous J these imply <G> = J and G is its Groebner basis."""
L = dict(l.split(' ', 1) for l in open('b1_polys.txt').read().splitlines())
import glob
p0 = sorted(glob.glob('gbp/G_*.txt'))[0]
s = 'ring rq=0,(Y,c,b,h),dp;\noption(redSB);\n'
s += 'execute("poly R1=" + read("R1_Q.txt") + ";");\n'
s += 'ideal I0 = %s,\n%s,\n%s,\nR1;\nideal J = homog(I0,h);\n' % (L['W'], L['Ds'], L['Es'])
s += 'int t=rtimer; execute("ideal G = " + read("b1_homog_Ip_GB_rec.txt") + ";"); "read seconds", rtimer-t, "size", size(G);\n'
p = p0.split('_')[-1][:-4]
s += 'ring rp=%s,(Y,c,b,h),dp; execute("ideal Gp = " + read("%s") + ";"); ideal LMp = lead(Gp);\n' % (p, p0)
s += 'setring rq; ideal LMp = imap(rp, LMp); int i; int lmok = (size(G)==size(LMp));\n'
s += 'if (lmok) { for(i=1;i<=size(G);i++){ if (leadmonom(G[i]) != LMp[i]) { lmok = 0; } } }\n"leading monomials equal those modulo %s:", lmok;\n' % p
s += 'attrib(G,"isSB",1); int inc=1; t=rtimer; for(i=ncols(J);i>0;i--){ if (reduce(J[i],G,1)!=0) { inc=0; } } "J contained in <G>:", inc, "seconds", rtimer-t;\n'
s += 't=rtimer; int v = system("verifyGB", G); "verifyGB:", v, "seconds", rtimer-t;\n"homogeneous input:", homog(J);\n'
s += 'if (lmok && inc && v) { short=0; write(":w b1_homog_Ip_GB_mine.txt", G); "VERIFIED: Groebner basis of homog(I) written"; }\nquit;\n'
open('b1_gb_verify.sing', 'w').write(s)
