# Refine complex candidates of ceobj.jl in BigFloat (damped Gauss-Newton on real and imaginary parts, mu = ||r||^2).
# Usage: julia ceref.jl tables.json file.sol [bits] [steps] [maxlines]
include(joinpath(@__DIR__, "eobj.jl"))
using JSON
const GAMI = [BigInt(g) for g in JSON.parsefile(ARGS[1])["gam"]]
function residc!(r, z::AbstractVector{T}, Tb) where {T}
    s = Tb.s; nt = Tb.nt
    A, b, nAb = unpack(z, Tb, nothing)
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
            acc += tr == 0 ? m * (pa - pb) : m * (pa * be[tr] - pb / GAMI[tr])
        end
        r[ri] = Tb.rg[ri] * acc
    end
    r
end
function cref_main()
    Tb = load(ARGS[1])
    bits = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 256
    nsteps = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 12
    maxl = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 1000
    setprecision(BigFloat, bits)
    nr = length(Tb.tm); nd = 0
    for (li, l) in enumerate(readlines(ARGS[2]))
        startswith(l, "#") && continue
        nd += 1; nd > maxl && break
        w = [parse(BigFloat, x) for x in split(l)]
        nz = length(w) ÷ 2
        function g!(r, w)
            z = complex.(w[1:nz], w[nz+1:end]); rc = zeros(eltype(z), nr)
            residc!(rc, z, Tb); r[1:nr] .= real.(rc); r[nr+1:end] .= imag.(rc); r
        end
        r = zeros(BigFloat, 2nr); hist = Float64[]
        for it in 1:nsteps
            g!(r, w); push!(hist, Float64(maximum(abs, r)))
            hist[end] < 1e-60 && break
            J = ForwardDiff.jacobian(g!, zeros(BigFloat, 2nr), w)
            w = w - (J' * J + sum(abs2, r) * I) \ (J' * r)
        end
        z = complex.(w[1:nz], w[nz+1:end]); A, b, _ = unpack(z, Tb, nothing)
        c = vec(sum(A, dims = 2))
        println("line $li: residual history ", join([@sprintf("%.1e", h) for h in hist], " "),
                @sprintf(" | max|Im A,b| %.3f max|A,b| %.3f", Float64(max(maximum(abs ∘ imag, A), maximum(abs ∘ imag, b))),
                         Float64(max(maximum(abs, A), maximum(abs, b)))),
                " c = ", join([@sprintf("%.3f%+.3fi", Float64(real(x)), Float64(imag(x))) for x in c], " "))
    end
end
cref_main()
