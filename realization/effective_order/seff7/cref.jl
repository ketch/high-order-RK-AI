# Refine complex solutions found by cvp.jl in Complex{BigFloat}, on the full formulation (A, b, beta) of
# ../eosearch.jl (residual gamma(t) [(alpha*beta)(t) - (beta*e)(t)], |t| <= p), and report the local dimension.
#
# Usage: julia cref.jl trees.json s solfile mode(full|d1) [bits=320]
# For each solution: Levenberg-Marquardt with mu = ||r||^2 on the realified problem; prints the residual history,
# max |x|, max |Im x|, and the singular values of the complex Jacobian at the refined point (numerical rank).
include(joinpath(@__DIR__, "cvp_lib.jl"))

function cresid!(r, x::AbstractVector{T}, D::TreeData, s::Int) where {T}
    A = zeros(T, s, s); k = 0
    for i in 2:s, j in 1:i-1
        k += 1; A[i, j] = x[k]
    end
    b = x[k+1:k+s]
    nt = D.nt
    Phi = ones(T, s, nt); APhi = zeros(T, s, nt)
    al = zeros(T, nt); be = zeros(T, nt)
    for t in 1:nt
        for c in D.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views mul!(APhi[:, t], A, Phi[:, t])
        al[t] = sum(b[i] * Phi[i, t] for i in 1:s)
        be[t] = D.bidx[t] > 0 ? x[D.bidx[t]] : zero(T)
    end
    for t in 1:nt
        acc = zero(T)
        for kc in D.cstart[t]:D.cstart[t+1]-1
            tr = D.ctrunk[kc]; m = D.cmult[kc]
            pa = one(T); pb = one(T)
            for q in D.fstart[kc]:D.fstart[kc+1]-1
                u = D.fidx[q]; pa *= al[u]; pb *= be[u]
            end
            acc += tr == 0 ? m * (pa - pb) : m * (pa * be[tr] - pb / D.gam[tr])
        end
        r[t] = acc * D.gam[t]
    end
    r
end

function main_cref()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); solfile = ARGS[3]; mode = ARGS[4]
    bits = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 320
    D1MODE[] = mode == "d1"
    D, nx = load_trees(fn, s)
    P = build_proj(D)
    nz = D1MODE[] ? s * (s - 1) ÷ 2 - 1 : s * (s - 1) ÷ 2 + s - 1
    nab = s * (s - 1) ÷ 2 + s
    lines = readlines(solfile)
    k = 0
    for ln in lines
        startswith(ln, "#") && continue
        k += 1
        y = parse.(Float64, split(ln))
        z = complex.(y[1:nz], y[nz+1:2nz])
        A, b, al = alpha_of(z, D, s)
        be = zeros(ComplexF64, D.nt); rr = zeros(ComplexF64, sum(size(P.NT[n], 1) for n in 2:D.p))
        vp_resid!(rr, z, D, P, s; betaout = be)
        x0 = zeros(ComplexF64, nx); q = 0
        for i in 2:s, j in 1:i-1
            q += 1; x0[q] = A[i, j]
        end
        x0[q+1:q+s] .= b
        for t in 1:D.nt
            D.bidx[t] > 0 && (x0[D.bidx[t]] = be[t])
        end
        setprecision(BigFloat, bits)
        x = Complex{BigFloat}.(x0)
        g = (rv, yv) -> begin
            local nn = length(yv) ÷ 2
            local xq = complex.(yv[1:nn], yv[nn+1:end])
            local rc = zeros(eltype(xq), D.nt)
            cresid!(rc, xq, D, s)
            rv[1:D.nt] .= real.(rc); rv[D.nt+1:end] .= imag.(rc)
            rv
        end
        yv = vcat(real.(x), imag.(x)); r = zeros(BigFloat, 2D.nt); g(r, yv)
        hist = Float64[]
        for it in 1:60
            nr = maximum(abs, r); push!(hist, Float64(nr))
            nr < big"1e-80" && break
            J = ForwardDiff.jacobian(g, zeros(BigFloat, 2D.nt), yv)
            F = sum(abs2, r); mu = F; acc = false
            for trial in 1:30
                Jaug = vcat(J, sqrt(mu) * Matrix{BigFloat}(I, length(yv), length(yv)))
                dy = -(qr(Jaug) \ vcat(r, zeros(BigFloat, length(yv))))
                rn = zeros(BigFloat, 2D.nt); g(rn, yv .+ dy)
                if sum(abs2, rn) < F
                    yv = yv .+ dy; r .= rn; acc = true; break
                end
                mu *= 100
            end
            acc || break
        end
        n = length(yv) ÷ 2
        xc = complex.(yv[1:n], yv[n+1:end])
        # complex Jacobian (holomorphic): columns from the realified Jacobian, d r / d Re x_j
        J = ForwardDiff.jacobian(g, zeros(BigFloat, 2D.nt), yv)
        Jc = complex.(Float64.(J[1:D.nt, 1:n]), Float64.(J[D.nt+1:end, 1:n]))
        sv = svdvals(Jc)
        @printf("sol %d: res %.3e maxabs %.3e maxim(A,b) %.3e  hist %s\n", k, Float64(maximum(abs, r)),
                Float64(maximum(abs, xc)), Float64(maximum(abs, imag.(xc[1:nab]))),
                join([@sprintf("%.0e", h) for h in hist], ","))
        println("   unknowns $n, equations $(D.nt); smallest singular values: ",
                join([@sprintf("%.2e", v) for v in sort(sv)[1:min(8, end)]], " "))
        println("   c = ", join([@sprintf("%.4f%+.4fi", real(v), imag(v)) for v in vec(sum(Complex{Float64}.(
            [i > j ? xc[(i-1)*(i-2)÷2 + j] : 0 for i in 1:s, j in 1:s]), dims = 2))], " "))
        flush(stdout)
    end
end

main_cref()
