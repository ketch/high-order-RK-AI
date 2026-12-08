#!/bin/bash
# tst.sh FILE STAGES ORDER SEED: both all-trees tests
python3 tools/forest_random.py $1 $2 $3 $4 110; python3 tools/series_test_own.py $1 $2 $3
