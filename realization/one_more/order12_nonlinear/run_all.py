"""nl4 search over several middle solutions. usage: run_all.py SEED SECONDS_EACH OUT idx..."""
import sys,subprocess
from refine_s import refine
S=[[0.2360295743,0.5523398133,1.6018249882,0.5268588636,1.7428405528],[0.2360295743,1.6018249882,0.5523398133,0.5268588636,1.7428405528],
   [0.3630226035,0.1518319141,0.9275606802,0.8429283878,-0.0597227663],[0.1540922538,1.8394732836,0.4716547488,0.5812831269,1.5607030265],
   [0.4534980122,0.2136349283,0.9279828212,0.8597934986,-0.1386853808],[0.1712623432,0.5090355651,1.9273480445,0.4301110963,2.2038845352],[0.2561251702,0.9864620741,0.2322437562,0.7878027785,-0.1566857875]]
for i in map(int,sys.argv[4:]):
    s=refine(S[i])[0]; print('middle',i,s,flush=True)
    print(subprocess.run([sys.executable,'nl4.py',sys.argv[1],sys.argv[2],sys.argv[3]]+[repr(x) for x in s],capture_output=True,text=True).stdout,flush=True)
