#!/bin/sh
set -eu
# The parent has already built its one-thread arithmetic helpers.
scratch=$1
cc -O3 $(pkg-config --cflags flint) last_pair/project.c $(pkg-config --libs flint) -o "$scratch/regular-project"
export LAST_RESIDUE="$scratch/last-residue.so"
cc -O3 -shared -fPIC $(pkg-config --cflags flint) last_pair/residue.c $(pkg-config --libs flint) -o "$LAST_RESIDUE"
python3 last_pair/normal.py "$scratch/regular-normal"
for prime in 65537 786433; do
    python3 end_checks/limited.py 90 "$scratch/regular-project" "$scratch/regular-normal" "$prime" "$scratch/regular-projection" "$scratch/regular-disc"
    python3 end_checks/limited.py 90 python3 last_pair/regular_fibre.py "$prime" "$scratch/regular-projection" "$scratch/regular-normal"
    python3 end_checks/limited.py 90 python3 -u last_pair/multiple.py "$prime" "$scratch/regular-projection" "$scratch/regular-normal" "$scratch/regular-disc"
done
python3 end_checks/limited.py 235 python3 -u last_pair/shape_degree.py
python3 end_checks/limited.py 120 python3 -u last_pair/rank_locus.py
python3 last_pair/a2_sections.py
python3 ../bb/export.py
python3 ../bb/controls.py
python3 ../bb/ia_finite.py
for state in Ib IIa; do
    python3 end_checks/limited.py 150 python3 -u ../bb/regular_b.py "$state"
    python3 end_checks/limited.py 120 python3 -u ../bb/singular_b.py "$state"
    python3 end_checks/limited.py 120 python3 -u ../bb/scales.py "$state"
done
python3 end_checks/limited.py 60 python3 -u ../bb/iib_shape.py
sh last_pair/extra.sh "$scratch"
sh last_pair/jets.sh "$scratch"

export SECTION_DET="$scratch/section-det"
cc -O2 $(pkg-config --cflags flint) last_pair/section_det.c $(pkg-config --libs flint) -o "$SECTION_DET"
for side in same reflected endpoint; do
    python3 end_checks/limited.py 110 python3 -u last_pair/a2_quartic_sections.py "$side"
done
python3 end_checks/limited.py 90 python3 -u last_pair/a2_quartic_tensor.py

sh last_pair/round3.sh "$scratch"
