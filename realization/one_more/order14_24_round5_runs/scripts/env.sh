# Environment for the round-5 runs: FLINT 3.6.0 / GMP from the msolve build environment (read-only use).
E=$HOME/rk_msolve/env
export PKG_CONFIG_PATH=$E/lib/pkgconfig
export LD_RUN_PATH=$E/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MSOLVE=$HOME/rk_msolve/inst/bin/msolve MSOLVE_SOURCE=$HOME/rk_msolve/src_master
D=$HOME/rk_o14_round5_runs/src/order14-24/bb/round5/workstation.sh
W=$HOME/rk_o14_round5_runs/work
