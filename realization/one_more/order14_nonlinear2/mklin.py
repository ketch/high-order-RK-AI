"""linsol.npy: double precision data (c, de, w, w', nodes of W_L, t_1, t_2) of all distinct real linear solutions; linsol.txt: 60 digits"""
import build as B, linhp as L, numpy as np
from mpmath import mp
out=[]; S=[]; txt=open('linsol.txt','w')
for v in L.load('logs/F4_real_linear.txt'):
    if v['w3']<v['w2'] and any(abs(v['c']-a['c'])<1e-7 and abs(v['w0']-a['w0'])<1e-6 and abs(v['d']-a['d'])<1e-6 for a in S): continue
    try: Y,r,M=B.lin(v,70); s=B.setup(Y)
    except Exception as e: print('failed',v['c'],e); continue
    if abs(r)>1e-50: print('not converged',v['c']); continue
    S.append(v); out.append([float(a) for a in [s['c'],s['de'],s['wa'],s['wb']]+list(s['x'])+list(s['t'].ravel())]); txt.write('%d '%(len(out)-1)+' '.join(mp.nstr(y,60) for y in Y)+'\n'); print(len(out)-1,np.array2string(np.array(out[-1]),precision=4,max_line_width=250,suppress_small=True))
np.save('linsol.npy',np.array(out))
