"""Runs realization/certify29/cert2.py UNCHANGED (runpy, same arguments) and then writes the certified enclosure of the 94-stage
tableau from its globals AA, bb: [midpoint to 700 digits, radius] with the radius increased by the rounding of the midpoint, so
that [midpoint +- radius] contains the ball of cert2.py.
usage: python3 -B export_cert2.py CERT2.py OUT.json -- (arguments of cert2.py)"""
import sys, runpy, json
cert2, out = sys.argv[1], sys.argv[2]; assert sys.argv[3] == '--'
sys.argv = [cert2]+sys.argv[4:]
G = runpy.run_path(cert2, run_name='__main__')
R = G['R']
def enc(t):
    s = t.mid().str(700, False); e = (abs(R(s)-t.mid())+t.rad()).mag()*R('1.001'); return [s, e.mag().str(5, False)]
json.dump({'A': [[enc(t) for t in r] for r in G['AA']], 'b': [enc(t) for t in G['bb']]}, open(out, 'w')); print('export: written', out, flush=True)
