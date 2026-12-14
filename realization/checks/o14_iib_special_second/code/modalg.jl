# Residue algebras A = F_p[y]/(h), h squarefree, and the Hensel-lifting checks used for simple places.
# A simple solution of a polynomial system over Z_(p) modulo p (invertible Jacobian over every residue field of A)
# lifts uniquely to a solution over the unramified extension of Z_p (Hensel); distinct roots of h give distinct
# characteristic-zero points; a unit of A lifts to a nonzero element.  Nothing here is modulo-p evidence alone.
using Nemo

const PR = 1000003
const Fp = Native.GF(PR)
const Fy, yv = polynomial_ring(Fp, "y")

polyFromAsc(a) = Fy([Fp(mod(BigInt(x), PR)) for x in a])

function qq2Fp(x::QQFieldElem)
    d = denominator(x)
    @assert mod(d, PR) != 0 "denominator divisible by p"
    Fp(mod(numerator(x), PR)) * inv(Fp(mod(d, PR)))
end

struct Alg
    h::fpPolyRingElem
    A::Any
end
function Alg(h::fpPolyRingElem)
    @assert degree(gcd(h, derivative(h))) == 0 "support not squarefree"
    A, _ = residue_ring(Fy, h)
    Alg(h, A)
end
el(G::Alg, f::fpPolyRingElem) = G.A(f)
cm(G::Alg) = x -> G.A(qq2Fp(x))
isunitA(G::Alg, x) = degree(gcd(lift(x), G.h)) == 0
iszeroA(G::Alg, x) = iszero(lift(x))
evA(G::Alg, P::Prep, vals) = ev(P, vals, cm(G))

# determinant over F_p[y] of a square matrix of algebra elements, reduced mod h; unit test
function detA(G::Alg, M)
    n = size(M, 1)
    Mm = matrix(Fy, n, n, [lift(M[i, j]) for i in 1:n for j in 1:n])
    d = det(Mm)
    G.A(d)
end

# solve M x = r over A (M square with unit determinant): Cramer
function solveA(G::Alg, M, r)
    n = size(M, 1)
    d = detA(G, M)
    @assert isunitA(G, d)
    di = inv(d)
    out = similar(r)
    for j in 1:n
        Mj = copy(M)
        for i in 1:n
            Mj[i, j] = r[i]
        end
        out[j] = detA(G, Mj) * di
    end
    out
end

# coprimality of the support with a polynomial over Q (given as a univariate QQ poly in k)
function coprime_with(G::Alg, g::QQPolyRingElem)
    gp = Fy([qq2Fp(coeff(g, i)) for i in 0:degree(g)])
    degree(gp) == degree(g) || return :degree_drop
    degree(gcd(gp, G.h)) == 0
end

# read the text export of centres.json (json2txt.py)
function read_centres(path)
    out = Dict{String,Vector{Vector{BigInt}}}()
    L = readlines(path); i = 1
    while i <= length(L)
        _, g, n = split(L[i]); n = parse(Int, n)
        out[g] = [parse.(BigInt, split(L[i+j])) for j in 1:n]
        i += n + 1
    end
    out
end
