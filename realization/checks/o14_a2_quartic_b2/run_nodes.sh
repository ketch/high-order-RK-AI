#!/bin/bash
# usage: run_nodes.sh p a b tag   (run inside the check folder; writes nodes_<tag>.out)
set -e
p=$1; a=$2; b=$3; tag=$4
SING=${SINGULAR:-Singular}
PY=${PYTHON:-python3}
python3 mk_nodes_sing.py $p $a $b nodes_$tag.sing mats_$tag.txt
rm -f mats_$tag.txt
$SING -q nodes_$tag.sing
$PY fibre.py $p mats_$tag.txt nodes_$tag.out
rm -f mats_$tag.txt
echo done
