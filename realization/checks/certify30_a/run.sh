#!/bin/sh
# Checker A of realization/certify30: all steps (workstation, in a work folder holding a copy `repo/` of the repository parts used,
# python-flint 0.9.0 on PYTHONPATH; launch.sh pins one single-threaded job to a core, caps memory at 32 GB and detaches it).
R=repo/realization
python3 -B exact_open_own.py $R/certify30/data/opening30.json                                   # [X] hypothesis (a) of Lemma D (laptop, 0.3 s)
A="$R/moderate/explicit12/data/u30P_1.json $R/certify30/data/opening30.json $R/certify28/data/pred28_exact.json $R/certify30/data/out30/box.json"
sh launch.sh 34 own_theirs   python3 -B own30.py $A theirs  own   1e-150,1e-200            # main run: cert2's slice, own Lemma-D sets
sh launch.sh 34 own_controls python3 -B own30.py $A theirs  own   1e-150 controls          # negative controls
# the final own_theirs run (logs/own_theirs.log) and the next two runs were made in sequence by seq34.sh (sh launch.sh 34 seq34 sh seq34.sh), which also reruns make_opening.py and exact_opening.py
sh launch.sh 34 own_cert2drop python3 -B own30.py $A theirs cert2 1e-150,1e-200            # cert2's Lemma-D sets
sh launch.sh 34 own_round60  python3 -B own30.py $A round60 own   1e-150,1e-200            # another point: fixed values rounded to 60 digits
sh launch.sh 37 trees_own16  python3 -B trees_own.py $R/certify30/data/out30/tableau.txt $R/moderate/explicit12/methods/erk30_100_a.txt 16 200
sh launch.sh 37 trees_own17  python3 -B trees_own.py $R/certify30/data/out30/tableau.txt $R/moderate/explicit12/methods/erk30_100_a.txt 17 100
