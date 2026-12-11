# Local-basin control at order 12: GBS(2,...,12) exactly on widths 4,4,4,3,...,3 (a solution), all free unknowns
# perturbed by SIG_PERT, then the same LM (hybrid). Usage: bash ctlp.sh SIGPERT K0 K1
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
GBS_NS=2,4,6,8,10,12 SIG_PERT=$1 ALG=hybrid $J lsearch.jl 12 4,4,4,3,3,3,3,3,3,3,3 gbs $2 $3 3000 ctlp 1
echo ALLDONE
