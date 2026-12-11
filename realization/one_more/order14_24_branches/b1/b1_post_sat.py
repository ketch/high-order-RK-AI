"""b1_post_sat.py GBFILE VARS OUT.sing : for an exact Groebner basis of I' = <W, D, E, R1> (no X,
no T; written by b1_homog_Ip.sing): exact saturation by m = c Y (Y-c) lc_Y(D) over Q, FGLM to the
lexicographic order, and the exact comparison of the squarefree b-eliminant with e(b)."""
import sys
gb, vs, out = sys.argv[1], sys.argv[2], sys.argv[3]
e = list(map(int, open('b1_e.txt').read().split()))
es = '+'.join('(%d)*b^%d' % (c, i) for i, c in enumerate(e) if c)
lcD = open('lcD.txt').read().strip()
s = 'LIB "elim.lib";\nring r1=0,(%s),dp;\noption(redSB);\nexecute("ideal S0=" + read("%s") + ";");\n' % (vs, gb)
s += 'int t=rtimer; S0=std(S0); "std (check) seconds", rtimer-t, "vdim", vdim(S0);\n'
s += 'poly m=c*Y*(Y-c)*(' + lcD + ');\n'
s += 't=rtimer; ideal S1=sat(S0,m); S1=std(S1); "saturation by m seconds", rtimer-t, "vdim", vdim(S1);\n'
s += 'ring rl=0,(%s),lp;\noption(redSB);\nideal L=fglm(r1,S1); "fglm done, size", size(L);\n' % vs
s += 'poly g=L[1]; "first lex element involves only b:", g==subst(g,%s);\n' % ','.join('%s,0' % v for v in vs.split(',') if v != 'b')
s += '"deg g", deg(g);\npoly e=' + es + ';\n'
s += 'poly sq=g/gcd(g,diff(g,b)); "deg squarefree part", deg(sq);\n'
s += '"e divides squarefree part:", reduce(sq, std(ideal(e)))==0; "squarefree part divides e:", reduce(e, std(ideal(sq)))==0;\n'
s += 'write(":w %s_satlexelim.txt", g);\nquit;\n' % gb
open(out, 'w').write(s)
