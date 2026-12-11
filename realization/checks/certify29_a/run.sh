#!/bin/sh
# Checker A of realization/certify29: all runs, in the order used (workstation, one core per job, see launch.sh).
# WORK: a folder with pylib/ (python-flint 0.9.0: pip install --target pylib python-flint==0.9.0), ballc.so (built from
# REPO/realization/checks/orders20_23_exact/ballc.c with FLINT 3, as in realization/certify29/run.sh), this folder's programs,
# and repo/ (a copy of the repository files used). Each line below was started with: sh launch.sh CORE MEMORY LOG command...
R=repo/realization; Z=$R/moderate/explicit12/data/P29E_fit_1.json; PRED=$R/certify28/data/pred28_exact.json; C=$R/certify29
# 1. reruns of the certificate itself, unchanged (folder rerun/ with ballc.so): exact opening (swap = 1) and c29s
#    sh launch.sh 31 8G rerun_open29s sh $C/run.sh repo rerun open29s
#    sh launch.sh 31 8G rerun_c29s    sh $C/run.sh repo rerun c29s
# 2. own certificate (own29.py): cert2's slice (both openings), own slice, negative controls
#    sh launch.sh 28 16G own_theirs_s  python3 -B own29.py $Z $C/data/opening29s.json $PRED $C/data/out29s/box.json theirs own_theirs_s.json 1e-200,1e-250
#    sh launch.sh 28 16G own_own_s2    python3 -B own29.py $Z $C/data/opening29s.json $PRED $C/data/out29s/box.json own:own_theirs_s.json own_own_s.json 1e-200,1e-250
#    sh launch.sh 28 16G own_theirs_ns python3 -B own29.py $Z $C/data/opening29.json  $PRED $C/data/out29/box.json  theirs own_theirs_ns.json 1e-200,1e-250
#    sh launch.sh 28 16G own_controls  python3 -B own29.py $Z $C/data/opening29s.json $PRED $C/data/out29s/box.json theirs ctl.json 1e-200 controls
# 3. the certified tableau enclosure of cert2.py (unchanged, through runpy), in folder exp/ (ballc.so, opening29s.json from step 1)
#    (cd exp && sh ../launch.sh 31 8G export_c29s python3 -B ../export_cert2.py ../$C/cert2.py tab29s_balls.json -- ../$Z opening29s.json ../$PRED 2000 out29s 1e-200,1e-250)
# 4. tree tests (trees29.py): midpoints of the committed tableaux; balls of the certified enclosure; controls
#    sh launch.sh 31 8G trees_mid_s  python3 -B trees29.py $C/data/out29s/tableau.txt 13 29 200
#    sh launch.sh 31 8G trees_mid_ns python3 -B trees29.py $C/data/out29/tableau.txt 13 29 200
#    sh launch.sh 28 8G trees_ball_s python3 -B trees29.py exp/tab29s_balls.json 13 29 200
#    sh launch.sh 28 8G trees_ctl    python3 -B trees29.py exp/tab29s_balls.json 10 12 20 1200 70,50,1e-200
