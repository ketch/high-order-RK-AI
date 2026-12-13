"""Make a copy of boundary.js that also exports the formal arcs (series coefficients) computed by infinity() and
rank5(), for use as Newton starting points in follow.py.  The arithmetic of the copy is unchanged."""
import sys, re
src, dst = sys.argv[1], sys.argv[2]
t = open(src).read()
old = " let e=valunit(d),f=valunit(tau);\n return {O,I,N,checks,k:checks[5]+1,d:e,num:f,tau:f-4*e};"
assert t.count(old) == 1
t = t.replace(old, " let e=valunit(d),f=valunit(tau);\n globalThis.ARCS.push({kind:'inf',a0,b0,F:F.map(s=>s.map(x=>x.map?x.map(String):x)),rho:String(rho)});\n return {O,I,N,checks,k:checks[5]+1,d:e,num:f,tau:f-4*e};")
old2 = " let e=valunit(d),f=valunit(tau);\n return {O,I,N,checks,k:checks[6]+1,d:e,num:f,tau:f-4*e};"
assert t.count(old2) == 1
t = t.replace(old2, " let e=valunit(d),f=valunit(tau);\n globalThis.ARCS.push({kind:'rank5',a0,b0,F:F.map(s=>s.map(x=>x.map?x.map(String):x))});\n return {O,I,N,checks,k:checks[6]+1,d:e,num:f,tau:f-4*e};")
t = t.replace('if (require.main === module) runRoundSeven(require("./boundary.json"), console.log);',
              'globalThis.ARCS=[];\nif (require.main === module) {runRoundSeven(require("./boundary.json"), console.error);'
              'console.log(JSON.stringify(globalThis.ARCS));}')
open(dst, 'w').write(t)
