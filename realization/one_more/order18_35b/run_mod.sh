# direct.py with msolve modulo 1073741827 (logs/direct_mod.log).   usage: WORK=scratch_folder sh run_mod.sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
r() { python3 direct.py $1 1073741827 msolve $2 $3 $4 >| $WORK/a.ms && rm -f $WORK/a.out && msolve -t 1 -g 2 -f $WORK/a.ms -o $WORK/a.out > /dev/null 2>&1 && echo "$* : $(python3 stair.py $WORK/a.out)"; }
for n in X1 X2 X3; do for d in 5 6 7 8; do r $n deg=$d; done; done
r X2 drop=2; r X2 deg=7 drop=2; r X2 deg=8 drop=2; r X1 deg=7 drop=1; r X3 deg=7 drop=1; r X1 deg=8 drop=1; r X3 deg=8 drop=1
