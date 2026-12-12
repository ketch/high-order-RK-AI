# Refine candidate points of eobj.jl in BigFloat (Levenberg-Marquardt steps with mu = ||r||^2), to tell genuine
# solutions (quadratic convergence to tiny residual) from spurious ones (stall).
# Usage: julia refine_b.jl tables.json c2 file.sol|file.best [bits] [steps]   (EOBJ_PC as for the search)
include(joinpath(@__DIR__, "eobj.jl"))
using JSON
const GAMI = [BigInt(g) for g in JSON.parsefile(ARGS[1])["gam"]]
function residb!(r, z::AbstractVector{T}, Tb, fixc2) where {T}
    s = Tb.s; nt = Tb.nt
    A, b, nAb = unpack(z, Tb, fixc2)
    Phi = ones(T, s, nt); APhi = zeros(T, s, nt); al = zeros(T, nt)
    for t in 1:nt
        for c in Tb.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views APhi[:, t] .= A * Phi[:, t]
        al[t] = sum(b[i] * Phi[i, t] for i in 1:s)
    end
    be = zeros(T, nt)
    for (k, t) in enumerate(Tb.btrees)
        be[t] = z[nAb+k]
    end
    for (ri, terms) in enumerate(Tb.tm)
        acc = zero(T)
        for (m, F, tr) in terms
            pa = one(T); pb = one(T)
            for u in F
                pa *= al[u]; pb *= be[u]
            end
            acc += tr == 0 ? m * (pa - pb) : m * (pa * be[tr] - pb / T(GAMI[tr]))
        end
        r[ri] = Tb.rg[ri] * acc
    end
    r
end
function main_refine()
    Tb = load(ARGS[1])
    bits = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 256
    nsteps = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 25
    setprecision(BigFloat, bits)
    fixc2 = ARGS[2] == "free" ? nothing : parse(BigFloat, ARGS[2])
    lines = readlines(ARGS[3])
    for (li, l) in enumerate(lines)
        startswith(l, "#") && continue
        v = [parse(BigFloat, w) for w in split(l)]
        s = Tb.s
        # file layout: A strict lower (all, incl. fixed a21), b (s), beta on btrees; convert to z (plain chart only)
        PC && error("refine: plain chart only")
        nA = s * (s - 1) ÷ 2
        Av = v[1:nA]; bv = v[nA+1:nA+s]; bev = v[nA+s+1:end]
        z = fixc2 === nothing ? vcat(Av, bv, bev) : vcat(Av[2:end], bv, bev)
        nr = length(Tb.tm); r = zeros(BigFloat, nr)
        g!(rr, zz) = residb!(rr, zz, Tb, fixc2)
        hist = Float64[]
        for it in 1:nsteps
            g!(r, z); push!(hist, Float64(maximum(abs, r)))
            hist[end] < 1e-60 && break
            J = ForwardDiff.jacobian(g!, zeros(BigFloat, nr), z)
            mu = sum(abs2, r)          # damped Gauss-Newton (LM with mu = ||r||^2), handles rank deficiency
            z = z - (J' * J + mu * I) \ (J' * r)
        end
        A, b, nAb = unpack(z, Tb, fixc2)
        if hist[end] < 1e-60
            tn = JSON.parsefile(ARGS[1])["trees"]
            br(x) = replace(x, "(" => "[", ")" => "]", "," => "", " " => "")
            open(ARGS[3] * ".line$(li).ref", "w") do io
                println(io, "# explicit RK, s = $s stages, effective order $(Tb.p) (refined by refine_b.jl, $(bits) bits)")
                println(io, "# source: checker B seff7, eobj.jl candidate from $(ARGS[3]) line $li, c2 = $(ARGS[2])")
                println(io, "# max |gamma(t) * ((alpha*beta)(t) - (beta*e)(t))| over |t| <= $(Tb.p): ", @sprintf("%.3e", hist[end]))
                println(io, "# convention: alpha then beta equals beta then exact flow; beta([]) = 0, beta = 0 on order-$(Tb.p) trees")
                for i in 2:s, j in 1:i-1
                    println(io, "a $i $j ", string(A[i, j]))
                end
                for i in 1:s
                    println(io, "b $i ", string(b[i]))
                end
                for (k, t) in enumerate(Tb.btrees)
                    println(io, "beta ", br(tn[t]), " ", string(z[nAb+k]))
                end
            end
        end
        println("line $li: residual history ", join([@sprintf("%.1e", h) for h in hist], " "),
                @sprintf(" | c2 %.3e maxAb %.3e", Float64(A[2, 1]), Float64(max(maximum(abs, A), maximum(abs, b)))))
    end
end
main_refine()
