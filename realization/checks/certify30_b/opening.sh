#!/bin/sh
# regenerate the exact opening of u30P_1 with the unchanged programs (step open30 of certify30/run.sh) and compare with the stored file
set -e
W=$(pwd); R=$W/../repo
sh $R/realization/certify30/run.sh $R $W open30
sha1sum opening30.json $R/realization/certify30/data/opening30.json
cmp opening30.json $R/realization/certify30/data/opening30.json && echo "opening30.json: byte-identical to certify30/data/opening30.json"
grep -E "True|False|kernel|irreducible" logs/exact_opening30.log
