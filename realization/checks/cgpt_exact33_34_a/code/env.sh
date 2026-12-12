# Workstation environment used for every run of this check (FLINT 3.6 from an existing conda prefix; pkg-config does not find FLINT by default).
export PKG_CONFIG_PATH=$HOME/rk_proofcheck/sing/lib/pkgconfig
export LD_LIBRARY_PATH=$HOME/rk_proofcheck/sing/lib
export TMPDIR=$WORK/tmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
