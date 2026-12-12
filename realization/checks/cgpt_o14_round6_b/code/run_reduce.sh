#!/bin/bash
# usage: run_reduce.sh STATE
st=$1
cd $HOME/rk_chk_o14r6_b
zcat $HOME/rk_o14_round5_runs/mine/$st.identity.gz | tee >(sha256sum > logs/${st}_identity_sha256.txt) | ./ureduce data/${st}_idmod 1000033 > logs/${st}_ureduce.log 2>&1
zcat $HOME/rk_o14_round5_runs/mine/$st.identity.gz | head -1 | sha256sum > logs/${st}_firstline_sha256.txt
zcat data/$st.header.gz | sha256sum >> logs/${st}_firstline_sha256.txt
sha256sum $HOME/rk_o14_round5_runs/work/$st.identity >> logs/${st}_identity_sha256.txt
