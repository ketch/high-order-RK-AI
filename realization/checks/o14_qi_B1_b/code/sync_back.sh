#!/bin/bash
# Copy logs and small data from the workstation folder into this check folder; replace home paths by ~/.
set -e
H=${WORKSTATION:?set WORKSTATION=user@host}
cd "$(dirname "$0")/.."
rsync -a $H:rk_o14_qi_B1_b/logs/ logs/
rsync -a $H:rk_o14_qi_B1_b/code/ code/
for f in forced.txt defs.sing zeroD_prime1_lex.txt pencil_5_6_factors.txt pencil_3_2_factors.txt pencil_quad_factors.txt pencil_quad_r0r1.txt G_line_2_3.txt G_line_-3_5.txt; do
  rsync -a $H:rk_o14_qi_B1_b/work/$f data/ 2>/dev/null || true
done
rsync -a $H:'rk_o14_qi_B1_b/work/zeroT*_lex.txt' data/ 2>/dev/null || true
LC_ALL=C sed -i '' -E 's#/home/[A-Za-z0-9_]+#~#g' logs/*.log
