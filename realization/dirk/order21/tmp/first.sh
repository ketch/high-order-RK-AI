#!/bin/bash
# first.sh IN TAG : tree equation, tableaux and tests for the joint zeros IN; also the linear tableau of the first one
julia tmp/zt.jl 1 40 tmp/so_$2.txt $1
[ -s tmp/so_$2.txt ] && shuf -n 3 tmp/so_$2.txt > tmp/sel_$2.txt && bash tmp/bt.sh tmp/sel_$2.txt $2 build43.jl 43 21 3
julia build43.jl $1 1 built/lin_$2.txt 520 lin && python3 tmp/forest_random.py built/lin_$2.txt 43 21
