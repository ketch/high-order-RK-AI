# Branch-2 projection on a compact curve: R2(k) = Res_u^(7,120)(C(k,u), Disc(k,u)), where Disc is the homogeneous
# discriminant of the binary sextic Phi(c,c0) (computed as Res_{5,5}(dPhi/dc, dPhi/dc0), a nonzero constant times
# the discriminant), Phi(c) = sum_j K_j M_j(f(k,u)) c^(j-1).  Exact integer values at integer k0.
# usage: julia r2eval.jl spec.json k_first k_last outfile
include("branch2.jl")
using JSON

function load_spec(path)
    d = JSON.parsefile(path)
    f = [[(t[1], t[2], parse(BigInt, t[3])) for t in p] for p in d["f"]]
    C = [(t[1], t[2], parse(BigInt, t[3])) for t in d["C"]]
    @assert all(t[4] == "1" for p in d["f"] for t in p) && all(t[4] == "1" for t in d["C"])
    f, C
end

function at_k(terms, k0, Zu)
    u = gen(Zu)
    sum((ZZ(c) * ZZ(k0)^i * u^j for (i, j, c) in terms); init = zero(Zu))
end

function sylvester(a::Vector, b::Vector, R)   # a, b: coefficients in increasing powers, formal degrees m, n
    m = length(a) - 1; n = length(b) - 1
    S = zero_matrix(R, m + n, m + n)
    for i in 1:n, j in 0:m
        S[i, i + m - j] = a[j+1]
    end
    for i in 1:m, j in 0:n
        S[n + i, i + n - j] = b[j+1]
    end
    S
end

function disc_u(fk, Zu)
    M = signedM(fk)
    a = [KC[j] * M[j] for j in 1:7]                 # a[i+1] = coefficient of c^i
    b = [(i + 1) * a[i+2] for i in 0:5]             # dPhi/dc
    e = [(6 - i) * a[i+1] for i in 0:5]             # dPhi/dc0
    det(sylvester(b, e, Zu))
end

function R2_at(f, C, k0, Zu)
    fk = [at_k(p, k0, Zu) for p in f]
    Ck = at_k(C, k0, Zu)
    degree(Ck) == 7 || return nothing
    D = disc_u(fk, Zu)
    iszero(D) && return ZZ(0)
    @assert degree(D) <= 120
    leading_coefficient(Ck)^(120 - degree(D)) * resultant(Ck, D)
end

function main()
    f, C = load_spec(ARGS[1])
    k1 = parse(Int, ARGS[2]); k2 = parse(Int, ARGS[3])
    Zu, u = polynomial_ring(ZZ, "u")
    open(ARGS[4], "w") do io
        for k0 in k1:k2
            t = @elapsed v = R2_at(f, C, k0, Zu)
            v === nothing && (println(io, k0, " skip"); continue)
            println(io, k0, " ", v)
            flush(io)
        end
    end
end
main()
