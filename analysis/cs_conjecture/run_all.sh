#!/bin/bash
# runs every line of the given job file (name + args), 16 at a time, then writes out/<jobfile>.done
cd ~/rk_cs
tac analysis/cs_conjecture/$1 | xargs -P ${NP:-16} -L 1 analysis/cs_conjecture/run_job.sh
touch out/$1.done
