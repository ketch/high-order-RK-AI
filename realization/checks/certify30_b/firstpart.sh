#!/bin/sh
# regenerate the first part with the unchanged programs of realization/certify30 (steps seed16, pred of its run.sh),
# then compare the result with realization/certify28/data/pred28_exact.json
set -e
W=$(pwd); R=$W/../repo
env PYTHONPATH=$HOME/rk_certify28/pylib sh $R/realization/certify30/run.sh $R $W seed16
env PYTHONPATH=$HOME/rk_certify28/pylib sh $R/realization/certify30/run.sh $R $W pred
sha1sum pred28_exact.json $R/realization/certify28/data/pred28_exact.json
cmp pred28_exact.json $R/realization/certify28/data/pred28_exact.json && echo "pred28_exact.json: byte-identical to certify28/data/pred28_exact.json"
