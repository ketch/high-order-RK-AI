#!/bin/bash
# Make the second scratch copy and raise the wall-time limit of limited.py from 58 s to 1800 s in both copies' run.sh files.
D=$HOME/rk_cgpt_red38_a
cp -a $D/repo60 $D/repo61
for r in repo60 repo61; do
  for f in cgpt/order38/run.sh cgpt/reduced33-38/run.sh; do
    cp $D/$r/$f $D/$r/$f.orig58
    sed -i 's/limited.py 58 /limited.py 1800 /' $D/$r/$f
  done
done
