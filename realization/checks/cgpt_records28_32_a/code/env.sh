# Workstation environment for every run of this check (FLINT 3 from an existing prefix; pkg-config does not find FLINT by default).
# WORK must be set to the workstation scratch folder (holding repo/ = copy of cgpt/, realization/, search/solutions/).
export PKG_CONFIG_PATH=$HOME/rk_proofcheck/sing/lib/pkgconfig
export LD_LIBRARY_PATH=$HOME/rk_proofcheck/sing/lib
export TMPDIR=$WORK/tmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
