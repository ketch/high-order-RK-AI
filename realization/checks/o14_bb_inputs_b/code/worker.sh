#!/bin/bash
# usage: worker.sh CPU W  -- runs the lines 2W-1, 2W of data/sample_plan.txt (one Ib list, one IIa list)
cpu=$1; w=$2
cd $HOME/rk_o14_bb_inputs_b
sed -n "$((2*w-1)),$((2*w))p" data/sample_plan.txt | while read st list; do
  unset PROFILE
  code/run.sh $cpu sample_w${w}_${st}.log $st $list
done
