#!/bin/bash
# sequential jobs on core 37 (started through run.sh); waits for the pattern job 789030 first
while kill -0 789030 2>/dev/null; do sleep 20; done
for f in pat7_q31 pat7_q101 pat7_q211 pat7_q401 pat8_q101 pat8_q211; do
  [ -s $f.json ] && python3 chk_replay.py $f.json > rep_$f.log 2>&1
done
python3 chk_h1pp.py 7 31 0 20000 1 h1pp_stored7.log s7r2b_best.json pat7_q31.json
python3 chk_h1pp.py 8 31 0 20000 1 h1pp_stored8.log big8_101_best.json
python3 chk_h1pp.py 10 41 0 20000 1 h1pp_stored10.log r10_304_best.json
python3 chk_h1pp.py 5 13 400 20000 11 h1pp_k5_q13.log
python3 chk_h1pp.py 6 13 300 20000 12 h1pp_k6_q13.log
python3 chk_h1pp.py 7 31 200 20000 13 h1pp_k7_q31.log
python3 chk_h1pp.py 8 31 100 20000 14 h1pp_k8_q31.log
python3 chk_search7.py 7 31 10 600 21 s7_calib10.json > s7_calib10.log 2>&1
python3 chk_search7.py 7 31 9 3000 22 s7_t9_q31.json > s7_t9_q31.log 2>&1
python3 chk_search7.py 7 31 9 1200 23 s7_t9_cont.json s7r2b_best.json > s7_t9_cont.log 2>&1
python3 chk_search7.py 7 101 9 900 24 s7_t9_q101.json > s7_t9_q101.log 2>&1
echo QUEUE1 DONE
