# Ends with d_9 = 11, second try: heads (stages 1..12) with U_6(12) != 0, i.e. the rows of order >= 6 (stages 7..12)
# dependent on T_5 (one equation; ../order18_30/NOTES.md Section 4, item 2: the extendable ends modulo a prime have
# U_6(12) = <v0>), then stage 13 of order 9 away from the earlier nodes.   julia d9head.jl SEED NHEAD NGRID
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function headres(g)
    Z = endof(g); F = [v[1:6] for v in [Z.nu[7], Z.nu[8], Z.nu[9], Z.nu[10], Z.n11, Z.n12]]; F = [v/sqrt(sum(abs2,v)) for v in F]
    q = compl(hc(F[1:5]))[:, 1]; [Z.E[2:3]; dot(q, F[6])]
end
function main(args)
    seed = parse(Int,args[1]); nh = parse(Int,args[2]); ng = parse(Int,args[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); g0 = w[24:29]; nfound = 0
    for h in 1:nh
        g, n = try; lm(headres, g0 .+ (0.02+0.3*rand())*randn(6); maxit=300)[1:2]; catch; (g0, Inf); end
        n < 1e-11 || continue; Z = endof(g); Z.d > 0 || continue
        nodes = [Z.x; Z.ev]; sep = minimum(abs(nodes[a]-nodes[b]) for a in 1:12 for b in a+1:12); sep < 1e-3 && continue
        s6 = svd(hc([v[1:6]/norm(v[1:6]) for v in [Z.nu[7], Z.nu[8], Z.nu[9], Z.nu[10], Z.n11, Z.n12]])).S
        F8 = [Z.n11, Z.n12]; z = vcat(stagezeros(F8, Vector{Float64}[], 9, ng), stagezeros(F8, Vector{Float64}[], 9, 3ng; kfix=0.0))
        good = [o for o in z if minimum(abs.(nodes .- o[1])) > 1e-3]
        @printf("head %d: res %.1e, node sep %.1e, sv of the 6 rows on T_5: %.1e %.1e; stage-13 zeros %d, away from earlier nodes %d\n", h, n, sep, s6[5], s6[6], length(z), length(good))
        for o in good; @printf("    x13 %.6f k13 %.6f sv_8 %.1e sv_9 %.1e\n", o...); nfound += 1; end
    end
    println("heads done; stage-13 zeros away from earlier nodes: $nfound")
end
main(ARGS_IN)
