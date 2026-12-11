# certlib.jl -- exact sparse polynomials with integer coefficients, high-precision Newton,
# and a complex Krawczyk test in Arb ball arithmetic (Arblib.jl).
#
# The certificate is for the EXACT system: every integer coefficient enters Arb exactly
# (or with a rigorous error radius); nothing is rounded to Float64.
#
# Krawczyk test (complex form).  f: C^n -> C^n polynomial, xt an approximate zero, Y ~ J(xt)^{-1},
# B = { z : |Re(z_i - xt_i)| <= r, |Im(z_i - xt_i)| <= r }.  K = xt - Y f(xt) + (I - Y J(B)) (B - xt),
# all in Arb rectangles.  If K lies in the interior of B (componentwise, real and imaginary parts),
# then f has exactly one zero in B, and it is regular (J nonsingular at it).
# (Mean value form in integral form: f(z)-f(xt) = (int_0^1 J(xt+t(z-xt)) dt)(z-xt), and the integral
# lies in the convex rectangle hull J(B).)

using Arblib, LinearAlgebra

const PREC = Ref(256)

struct SPoly
    coeffs::Vector{BigInt}
    exps::Matrix{Int}      # nterms x nvars
end

nvars(p::SPoly) = size(p.exps, 2)

# ---------------------------------------------------------------- parsing
# Expanded polynomials in Singular/msolve syntax: "3*X^2*Y - 5*b + 7".
function parse_poly(s::AbstractString, vars::Vector{String})
    s = replace(s, " " => "", "\n" => "", ";" => "", "," => "")
    vidx = Dict(v => i for (i, v) in enumerate(vars))
    terms = String[]
    buf = IOBuffer()
    for (k, ch) in enumerate(s)
        if (ch == '+' || ch == '-') && k > 1 && s[k-1] != '^'
            push!(terms, String(take!(buf)))
        end
        write(buf, ch)
    end
    push!(terms, String(take!(buf)))
    cs = BigInt[]
    ex = Vector{Vector{Int}}()
    for t in terms
        isempty(t) && continue
        sign = 1
        if t[1] == '+'
            t = t[2:end]
        elseif t[1] == '-'
            sign = -1; t = t[2:end]
        end
        c = big(1)
        e = zeros(Int, length(vars))
        for f in split(t, '*')
            isempty(f) && continue
            if isdigit(f[1])
                c *= parse(BigInt, f)
            else
                if occursin('^', f)
                    v, pw = split(f, '^')
                    e[vidx[v]] += parse(Int, pw)
                else
                    e[vidx[f]] += 1
                end
            end
        end
        push!(cs, sign * c); push!(ex, e)
    end
    # combine equal monomials
    d = Dict{Vector{Int},BigInt}()
    for (c, e) in zip(cs, ex)
        d[e] = get(d, e, big(0)) + c
    end
    ks = [k for k in keys(d) if d[k] != 0]
    E = zeros(Int, length(ks), length(vars))
    C = BigInt[]
    for (i, k) in enumerate(ks)
        E[i, :] = k; push!(C, d[k])
    end
    SPoly(C, E)
end

function deriv(p::SPoly, j::Int)
    keep = findall(p.exps[:, j] .> 0)
    C = [p.coeffs[i] * p.exps[i, j] for i in keep]
    E = p.exps[keep, :]
    E[:, j] .-= 1
    SPoly(C, E)
end

totaldeg(p::SPoly) = isempty(p.coeffs) ? 0 : maximum(sum(p.exps, dims=2))

# chart of (P^1)^n in which the unknowns idx are replaced by their reciprocals:
# exponent e -> d_j - e, d_j = degree of p in unknown j (p's own bihomogenization)
function reverse_vars(p::SPoly, idx::Vector{Int})
    E = copy(p.exps)
    for j in idx
        d = maximum(E[:, j]; init=0)
        E[:, j] .= d .- E[:, j]
    end
    SPoly(copy(p.coeffs), E)
end

# ---------------------------------------------------------------- evaluation
# generic evaluation with powers precomputed; T = Complex{BigFloat}, ComplexF64, or Acb
function evalpoly(p::SPoly, pw::Vector{<:Vector{T}}, zero_::T) where {T}
    s = zero_ * 0
    n = nvars(p)
    for i in eachindex(p.coeffs)
        t = pw[1][p.exps[i, 1]+1]
        for j in 2:n
            t = t * pw[j][p.exps[i, j]+1]
        end
        s += T === Acb ? Acb(p.coeffs[i]; prec=PREC[]) * t : p.coeffs[i] * t
    end
    s
end

function powers(x::Vector{T}, maxdeg::Vector{Int}) where {T}
    [begin
        v = Vector{T}(undef, maxdeg[j] + 1)
        v[1] = one(x[j])
        for k in 1:maxdeg[j]
            v[k+1] = v[k] * x[j]
        end
        v
    end for j in eachindex(x)]
end

struct Sys
    F::Vector{SPoly}
    J::Matrix{SPoly}
    vars::Vector{String}
    maxdeg::Vector{Int}
end

function Sys(F::Vector{SPoly}, vars)
    n = length(vars)
    J = [deriv(F[i], j) for i in eachindex(F), j in 1:n]
    md = [maximum(maximum(p.exps[:, j]; init=0) for p in F) for j in 1:n]
    Sys(F, J, vars, md)
end

function evalF(S::Sys, x::Vector{T}) where {T}
    pw = powers(x, S.maxdeg)
    z = zero(x[1])
    [evalpoly(p, pw, z) for p in S.F]
end
function evalJ(S::Sys, x::Vector{T}) where {T}
    pw = powers(x, S.maxdeg)
    z = zero(x[1])
    [evalpoly(p, pw, z) for p in S.J]
end

# ---------------------------------------------------------------- Newton in BigFloat
function newton_refine(S::Sys, x0::Vector{<:Number}; prec=256, iters=40, tol=nothing)
    setprecision(BigFloat, prec) do
        x = Complex{BigFloat}.(x0)
        tol === nothing && (tol = big(2.0)^(-prec + 20))
        for it in 1:iters
            f = evalF(S, x)
            Jm = evalJ(S, x)
            dx = try
                Jm \ f
            catch e
                e isa LinearAlgebra.SingularException || rethrow()
                return x, false
            end
            x = x - dx
            if maximum(abs.(dx)) <= tol * max(1, maximum(abs.(x)))
                return x, true
            end
        end
        return x, false
    end
end

# ---------------------------------------------------------------- Krawczyk in Arb
acb(z::Complex{BigFloat}) = Acb(real(z), imag(z); prec=PREC[])
acb(z::Number) = Acb(BigFloat(real(z)), BigFloat(imag(z)); prec=PREC[])

# upper bound of |Re| and |Im| of an Acb as BigFloat (rigorous)
function absub(a)
    # arb_get_abs_ubound_arf rounds upward; Arf and BigFloat both have PREC[] bits, so the
    # conversion is exact
    u = Arf(prec=PREC[])
    Arblib.get_abs_ubound!(u, a; prec=PREC[])
    setprecision(BigFloat, PREC[]) do
        BigFloat(u)
    end
end

"""
    krawczyk(S, xt; r) -> (ok, r)

xt: approximate zero (Complex{BigFloat}); tries radii r, r*10, ... and returns the first certified one.
Returns (true, r) if K(B) lies in the interior of B for the box of half-width r (real and imaginary).
"""
function krawczyk(S::Sys, xt::Vector{Complex{BigFloat}}; r0=nothing, tries=12)
    n = length(xt)
    setprecision(BigFloat, PREC[]) do
        Jt = evalJ(S, xt)
        Ym = inv(Jt)                     # approximate inverse, any matrix is allowed
        Ya = [acb(Ym[i, j]) for i in 1:n, j in 1:n]
        xa = [acb(xt[i]) for i in 1:n]
        fa = evalF(S, xa)                # exact f(xt) enclosed
        Yf = [sum(Ya[i, j] * fa[j] for j in 1:n) for i in 1:n]
        nf = maximum(absub(Arblib.realref(v)) + absub(Arblib.imagref(v)) for v in Yf)
        r = r0 === nothing ? max(4 * nf, big(2.0)^(-PREC[] + 40)) : big(r0)
        for t in 1:tries
            # box B
            ball = Arb(0; prec=PREC[]); Arblib.add_error!(ball, Arb(r; prec=PREC[]))   # ball = [-r, r] (radius rounded up)
            # ball = [-r, r]
            B = [Acb(Arblib.realref(xa[i]) + ball, Arblib.imagref(xa[i]) + ball; prec=PREC[]) for i in 1:n]
            JB = evalJ(S, B)
            D = [Acb(ball, ball; prec=PREC[]) for i in 1:n]    # B - xt
            ok = true
            for i in 1:n
                Ki = -Yf[i]
                for k in 1:n
                    M = (i == k ? Acb(1; prec=PREC[]) : Acb(0; prec=PREC[])) - sum(Ya[i, j] * JB[j, k] for j in 1:n)
                    Ki += M * D[k]
                end
                # need |Re Ki| < r and |Im Ki| < r
                if !(absub(Arblib.realref(Ki)) < r && absub(Arblib.imagref(Ki)) < r)
                    ok = false; break
                end
            end
            ok && return true, r
            r *= 16
        end
        return false, r
    end
end

# rectangles [xt_i - r, xt_i + r] (real and imaginary) disjoint?
function boxes_disjoint(xs::Vector{Vector{Complex{BigFloat}}}, rs::Vector{BigFloat})
    n = length(xs)
    bad = Tuple{Int,Int}[]
    for a in 1:n, b in a+1:n
        sep = false
        for i in eachindex(xs[a])
            d = rs[a] + rs[b]
            if abs(real(xs[a][i]) - real(xs[b][i])) > d * (1 + big(2.0)^-50) ||
               abs(imag(xs[a][i]) - imag(xs[b][i])) > d * (1 + big(2.0)^-50)
                sep = true; break
            end
        end
        sep || push!(bad, (a, b))
    end
    bad
end

# evaluate a polynomial on the box around xt with half-width r; return the Acb enclosure
function eval_on_box(p::SPoly, xt::Vector{Complex{BigFloat}}, r::BigFloat)
    ball = Arb(0; prec=PREC[]); Arblib.add_error!(ball, Arb(r; prec=PREC[]))   # ball = [-r, r] (radius rounded up)
    B = [Acb(Arb(real(z); prec=PREC[]) + ball, Arb(imag(z); prec=PREC[]) + ball; prec=PREC[]) for z in xt]
    md = [maximum(p.exps[:, j]; init=0) for j in 1:length(xt)]
    pw = powers(B, md)
    evalpoly(p, pw, zero(B[1]))
end

# 0 excluded from an Acb?
excludes_zero(a::Acb) = !Arblib.contains_zero(a)
