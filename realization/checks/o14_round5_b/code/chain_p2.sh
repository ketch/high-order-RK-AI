#!/bin/sh
# full pipeline at a second prime (run from the workstation working folder)
P=$1
J="julia --project=env"
mkdir -p p$P && cd p$P && ln -sf ../env env && ln -sf ../code code && ln -sf ../ia-eliminant.txt . &&
$J code/curve.jl $P curve_$P.txt code/ia_strings.txt &&
$J code/sample.jl $P curve_$P.txt 6000 5 samp_$P.txt &&
$J code/recon.jl $P ia-eliminant.txt 1000 samp_$P.txt &&
$J code/extra.jl $P recon_num_$P.txt ia-eliminant.txt cofactor_$P.txt &&
$J code/roots.jl $P curve_$P.txt ia-eliminant.txt elim &&
$J code/roots.jl $P curve_$P.txt cofactor_$P.txt elim &&
echo CHAIN DONE
