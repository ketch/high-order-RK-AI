# Environment for the round-8 pencil runs: FLINT 3.6.0 / GMP from the msolve build environment (read-only use),
# a venv with SymPy 1.14.0 and NumPy 2.3 (the system SymPy 1.12 breaks some parent scripts).
E=$HOME/rk_msolve/env
export PKG_CONFIG_PATH=$E/lib/pkgconfig
export LD_RUN_PATH=$E/lib
export LD_LIBRARY_PATH=$E/lib
R=$HOME/rk_o14_round8_pencil
export PATH=$R/venv/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
S=$R/src/order14-24/bb/round8
W=$R/work
