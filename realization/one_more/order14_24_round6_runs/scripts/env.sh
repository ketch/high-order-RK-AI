# Environment for the round-6 II-beta runs: FLINT 3.6.0 / GMP from the msolve build environment (read-only use).
E=$HOME/rk_msolve/env
export PKG_CONFIG_PATH=$E/lib/pkgconfig
export LD_RUN_PATH=$E/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
R=$HOME/rk_o14_round6_iib
S=$R/src/order14-24/bb/round6
W=$R/work
