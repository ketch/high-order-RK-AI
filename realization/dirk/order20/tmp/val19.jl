# val19.jl LIVE : planted test of v19 (vis.jl): residual and rank at known live zeros of order 19 (output of w19.jl), and LM from perturbed values
include("../full19.jl"); using Random, Printf
rng = MersenneTwister(1); f(u) = v19(u;EX=[1,3])
function go()
    for l in unique(x->x[1:30],readlines(ARGS[1]))[1:4]
        z = parse.(Float64,split(l)); R = right19(z); G = gnu(ker(R.X.nu[7:10],6)); u = [z[1:9];G;R.k[13];R.x[13]]; J = ForwardDiff.jacobian(f,u); @printf("residual %.1e  singular values %s\n",norm(f(u)),string(round.(svdvals(J),sigdigits=2))); sc = [ones(9);.004;.06;.3;.6;.6;.3;.3;1]
        for e in (1e-3,1e-2,3e-2,1e-1); n = 0; for _ in 1:10; r = trycatch(()->lm(f,u+e*sc.*randn(rng,17);maxit=150,stepmax=.3)); (r!==nothing && r[2]<1e-9 && sep([0;r[1][1:9]])>1e-3) && (n += 1); end; println("  perturbation ",e,": ",n," of 10 runs reach a zero with separated nodes"); end; flush(stdout)
    end
end
go()
