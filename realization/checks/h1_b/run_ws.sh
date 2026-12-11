#!/bin/bash
# workstation launch: two single-threaded jobs pinned to cores 4 and 6, 8 GB cap each; PIDs in pids.txt
cd ~/rk_chk_h1_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cat > job4.sh <<'J'
ulimit -v 8000000
for f in sparse sparsepoly pointmix mono; do
  /usr/bin/time -v python3 run_fam.py $f 6 12 4000 104 41 53 logs/fam_$f.log 2> logs/time_$f.txt
done
J
cat > job6.sh <<'J'
ulimit -v 8000000
/usr/bin/time -v python3 run_fam.py backward 6 12 4000 106 41 53 logs/fam_backward.log 2> logs/time_backward.txt
/usr/bin/time -v python3 run_fam.py backsharp 6 12 2000 116 41 53 logs/fam_backsharp.log 2> logs/time_backsharp.txt
/usr/bin/time -v python3 climb.py 6 12 150000 126 47 logs/climb_47.log 2> logs/time_climb47.txt
/usr/bin/time -v python3 climb.py 7 12 150000 136 61 logs/climb_61.log 2> logs/time_climb61.txt
J
nohup setsid taskset -c 4 bash job4.sh > logs/job4.out 2>&1 < /dev/null & echo "job4 $!" >> pids.txt
nohup setsid taskset -c 6 bash job6.sh > logs/job6.out 2>&1 < /dev/null & echo "job6 $!" >> pids.txt
