set -e
python3 -B mk_cert_input.py own own_pred.json 1e-590 cert_in_own.json
python3 -B mk_cert_input.py fix repo/realization/certify28/data/pred28_exact.json 1e-418 cert_in_fix.json
export CERT_COMPARE=repo/realization/moderate/explicit8/methods/erk28_89_a.txt  # erk28_89_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
echo "=== cert2.py with the first part of own_pred.py"
python3 -B repo/realization/certify28/cert2.py repo/realization/moderate/explicit8/data/t28b_1.json repo/realization/certify28/data/opening28.json cert_in_own.json 2000 out_own 1e-200,1e-250
echo "=== cert2.py with pred28_exact.json, radii raised to cover the 420-digit midpoints"
python3 -B repo/realization/certify28/cert2.py repo/realization/moderate/explicit8/data/t28b_1.json repo/realization/certify28/data/opening28.json cert_in_fix.json 2000 out_fix 1e-200,1e-250
