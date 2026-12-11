#!/bin/bash
ulimit -v 8388608
SING=~/rk_proofcheck/sing/bin/Singular; PY=~/rk_o14branches/venv/bin/python
/usr/bin/time -v $SING -q sat_warning.sing > logs/sat_warning.log 2> logs/sat_warning.time
/usr/bin/time -v $PY calib_check.py kindB_br2.sys 536870909 12 $SING > logs/calib_kindB_br2.log 2> logs/calib_kindB_br2.time
/usr/bin/time -v $PY roots.py > logs/roots.log 2> logs/roots.time
echo done
