#!/bin/sh
# tree test by spans with every stage coordinate scaled before the rank decisions (rowscale), thresholds 2^-650 and 2^-500
export PYTHONPATH=$HOME/rk_certify28/pylib
python3 -B own_trees30.py own_theirs.json 1200 30 650 rowscale
python3 -B own_trees30.py own_theirs.json 1200 30 500 rowscale | grep -E "order (2[0-9]|3[01])|RESULT"
