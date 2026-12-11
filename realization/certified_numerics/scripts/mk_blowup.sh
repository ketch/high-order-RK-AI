#!/bin/bash
# mk_blowup.sh DROP : Singular script for the blown-up square subsystem without generator DROP (1..5 = W,Ds,Es,Xr,V)
cd ~/rk_certnum
python3 scripts/mk_sing.py data/b1_polys.txt data/lcD.txt H_drop$1.sing 0 scripts/tailH.sing
sed -i "s/DROPVAL/$1/" H_drop$1.sing
