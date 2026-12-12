#!/bin/sh
# corrected pipeline: seed enclosure regenerated, pred28.py (unchanged) on the corrected dump, radii of its output corrected,
# cert2.py (unchanged) through rerun_cert2.py, then own2.py (both slices) and own_trees.py on the new data
set -e
R=$HOME/rk_check28b/repo/realization; C16=$R/checks/orders16_21_exact; S31=$R/../search/solutions/s31_p16_realization_first.txt
echo "== seed16"; python3 -B $C16/a16.py $S31 a16_mine.pkl 4000 > logs/p2_a16.log 2>&1; python3 -B $C16/b16.py a16_mine.pkl $S31 4000 s31_320_mine.txt > logs/p2_b16.log 2>&1
cmp s31_320_mine.txt s31_320.txt && echo "s31_320.txt regenerated: identical"
echo "== pred28 (corrected dump)"; python3 -B $R/certify28/pred28.py s31_320_mine.txt pred_dump_fixed.json pred28_exact2.json 2000 exact 1e-318 > logs/p2_pred28.log 2>&1
python3 -B fix_radii.py pred28_exact2.json pred28_fixed2.json
echo "== cert2"; CERT_COMPARE=$R/moderate/explicit8/methods/erk28_89_a.txt python3 -B rerun_cert2.py $R/certify28/cert2.py fixed28b.json -- $R/moderate/explicit8/data/t28b_1.json opening28.json pred28_fixed2.json 2000 out28_fixed2 1e-200,1e-250 > logs/p2_cert2.log 2>&1  # erk28_89_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
python3 -c "import json; D=json.load(open(\"fixed28b.json\")); json.dump({\"A\": D[\"A\"], \"b\": D[\"b\"], \"note\": D[\"tableau_note\"]}, open(\"tableau28_fixed2.json\",\"w\"))"
echo "== own2"; python3 -B own2.py theirs fixed28b.json $R/moderate/explicit8/data/t28b_1.json opening28.json pred28_fixed2.json 2000 1e-200,1e-250 own_theirs2.json > logs/p2_own_theirs.log 2>&1
python3 -B own2.py own fixed28b.json $R/moderate/explicit8/data/t28b_1.json opening28.json pred28_fixed2.json 2000 1e-200,1e-250 own_own2.json > logs/p2_own_own.log 2>&1
echo "== trees"; python3 -B own_trees.py tableau28_fixed2.json 1500 13 28 > logs/p2_trees.log 2>&1
python3 -B check_marks.py pred28_fixed2.json > logs/p2_check_marks.log 2>&1
echo "== done"
