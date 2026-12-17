# Order 20, stage-by-stage count of the left end of type S' (39 stages, ../order20c/leftW.jl) and of the variant S'-
# (38 stages: stage 13 of weight 0 removed from Z and made live, i.e. Z = 2..12, live stage 13 of order 8 with
# functional delta_x1, live stages 14, 15, 16 of order 9), by numerical rank at regular zeros.
#   julia chain20.jl MODE MASK SEED NOUTER NINNER      MODE = P (S') or Q (S'-); MASK: k of the order-9 stages 2..4 ('0' or 'f')
# Run in a folder with the programs of ../order20c. Layout of h:
#   P: g (6) | k13, x13 | x1, k14 | then per order-9 stage j = 2..4: x_j, s_j, k_j      (as resW in leftW.jl)
#   Q: g (6) | x1, k13 | then per order-9 stage j = 2..4: x_j, s_j, k_j
# Level 1 = stages of weight 0 and the first live stage; level j = up to the j-th live stage. Regular zero: |res| < 1e-11,
# real nodes of stages 11, 12, all left nodes >= 1e-3 apart, live nodes in (-1, 2), Jacobian not flat.
include("leftW.jl")
using Printf, Random
function res20(h::AbstractVector{S}, mode, up, free) where S
    p = gp(h[1:6]; k3=zero(S)+.1, k4=zero(S)+.15); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6)); rows = [R.P[:,1], R.P[:,2]]
    if mode == "P"
        n13,e = stage13(R.P[:,1],R.P[:,2],nu[9],nu[10],h[7],h[8]); push!(E,e); push!(rows, n13); ix1 = 9; k1 = h[10]; pos = 10
    else
        ix1 = 7; k1 = h[8]; pos = 8
    end
    U7 = ker([nu[9],nu[10],rows...],7); e1 = unit(evp(h[ix1],9)); out = [E; shift(JJ(U7),U7,k1)'*e1[1:8]]; push!(rows, e1[1:8]); xs = [h[ix1]]
    for j in 2:up
        xj = h[pos+1]; sj = h[pos+2]; kj = free[j-1] ? h[pos+3] : zero(S); pos += 2+free[j-1]
        U = ker(rows,8); n = evp(xj,9)-sj*evp(h[ix1],9); n /= sqrt(sum(abs2,n)); out = [out; shift(JJ(U),U,kj)'*n]; push!(rows, unit(n[1:8])); push!(xs, xj)
    end
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); ev = [t+sqrt(max(d,zero(S))), t-sqrt(max(d,zero(S)))]
    out, [x; ev; mode == "P" ? [h[8]] : S[]; xs], d
end
function main()
    mode = ARGS[1]; free = [c == 'f' for c in ARGS[2]]; seed = parse(Int,ARGS[3]); no = parse(Int,ARGS[4]); ni = parse(Int,ARGS[5]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); g0 = w[24:29]
    reach = zeros(Int,4); dims = [Dict{Int,Int}() for _ in 1:4]; rej = Dict{String,Int}()
    function regular(h, up)
        r, c, d = res20(h, mode, up, free); d <= 0 && return "complex nodes 11, 12"
        sep = minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)); sep < 1e-3 && return "equal nodes"
        any(abs.(c[end-up+1:end] .- 0.5) .> 1.5) && return "live node outside"
        ""
    end
    for o in 1:no
        h = mode == "P" ? [g0 .+ (0.02+0.3*rand())*randn(6); 0.3*randn(); -0.5+2*rand(); -0.5+2*rand(); 0.3*randn()] : [g0 .+ (0.02+0.3*rand())*randn(6); -0.5+2*rand(); 0.3*randn()]
        for lev in 1:4
            f = u -> res20(u, mode, lev, free)[1]; ok = false
            for i in 1:(lev == 1 ? 1 : ni)
                st = copy(h); lev > 1 && (append!(st, [-0.5+2*rand(), randn()]); free[lev-1] && push!(st, 0.3*randn()))
                q, n, it = try; lm(f, st; maxit=400); catch; (st, Inf, 0); end
                n < 1e-11 || continue
                why = regular(q, lev); if why != ""; key = "level $lev: $why"; rej[key] = get(rej,key,0)+1; continue; end
                s = svd(ForwardDiff.jacobian(f, q)).S; s[1] < 1e-2 && (key = "level $lev: flat"; rej[key] = get(rej,key,0)+1; continue)
                dd = length(q)-count(s .> 1e-7*s[1]); dims[lev][dd] = get(dims[lev],dd,0)+1; reach[lev] += 1
                reach[lev] <= 3 && @printf("outer %d level %d: res %.1e, %d unknowns, family dim %d, sv %s\n", o, lev, n, length(q), dd, join([@sprintf("%.1e",x) for x in s]," "))
                h = q; ok = true; break
            end
            ok || break
        end
    end
    println("$mode mask $(ARGS[2]) seed $seed: regular zeros reached at levels 1..4: $reach")
    for lev in 1:4; println("  level $lev: family dim => count $(dims[lev])"); end
    println("  rejected: $rej")
end
main()
