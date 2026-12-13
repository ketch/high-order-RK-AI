# Check B, round 10: compare the 23 input polynomials of ChatGPT's round-8 file `iib` (read as data) with our own
# derivation (setup.jl, from the II-beta opening definition and the recurrence rows; check B of round 8).
# iib layout (round8/exact.cpp): 23 blocks; block r: count, then lines "i j a b" = (a/b) k^i X^j.
#   r = 0..3: E_0..E_3 (node cubic in D);  4..6: numerator of T (quadratic in D);  7..9: numerator of s;
#   10..13: numerator of beta (cubic in D);  14..16: u (cofactor denominator, quadratic in D);  17..22: n_1..n_6.
# Output: for each block, whether iib = constant * (our polynomial), and the constant. [X]
include(joinpath(@__DIR__, "setup.jl"))
k, X, D, c = kk, XX, DD, cc
function read_iib(file)
    toks = split(read(file, String))
    pos = 1; out = typeof(k)[]
    for r in 1:23
        n = parse(Int, toks[pos]); pos += 1
        p = zero(RR)
        for _ in 1:n
            i, j, a, b = parse.(Int, toks[pos:pos+3]); pos += 4
            p += QQ(a, b) * k^i * X^j
        end
        push!(out, p)
    end
    println("iib: read 23 blocks, ", length(toks) - pos + 1, " further tokens not used (exact.cpp reads 23 blocks)")
    out
end
iib = read_iib(ARGS[1])
B = build()
coefD(p, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(p), exponent_vectors(p)); ex[3] == i && (q += cf * k^ex[1] * X^ex[2]); end; q)
own = typeof(k)[]
for i in 0:3; push!(own, coefD(B.E, i)); end
for i in 0:2; push!(own, coefD(B.t, i)); end
for i in 0:2; push!(own, coefD(B.sg, i)); end
for i in 0:3; push!(own, coefD(B.bb, i)); end
for i in 0:2; push!(own, coefD(B.u, i)); end
for j in 1:6; push!(own, B.n[j]); end
names = ["E0","E1","E2","E3","t0","t1","t2","s0","s1","s2","b0","b1","b2","b3","u0","u1","u2","n1","n2","n3","n4","n5","n6"]
degD = [degree(B.E, 3), degree(B.t, 3), degree(B.sg, 3), degree(B.bb, 3), degree(B.u, 3)]
println("own degrees in D of E, t, s-num, beta-num, u: ", degD, "  (content gc removed: ", B.gc, ")")
println("own E content in D removed: gE = ", B.gE)
# ratio per block: must be a common constant within each group (E; t,s,beta,u share the Cramer denominator; n)
function ratio(a, b)
    iszero(a) && iszero(b) && return "both zero"
    (iszero(a) || iszero(b)) && return "MISMATCH (one zero)"
    lc = leading_coefficient(a) // leading_coefficient(b)
    a == lc * b ? lc : "NOT PROPORTIONAL"
end
rs = Any[]
for r in 1:23
    rr = ratio(iib[r], own[r]); push!(rs, rr)
    println(names[r], ": iib/own = ", rr, "   total degree ", total_degree(iib[r]), " (k ", degree(iib[r], 1), ", X ", degree(iib[r], 2), ")")
end
grp = [1:4, 5:16, 17:23]
for g in grp
    vals = unique(rs[g][.!(rs[g] .== "both zero")])
    println("group ", names[g[1]], "..", names[g[end]], ": distinct ratios ", vals)
end
# delta as used in round 10
delta = k * (6 * X^2 - 15 * X + 10) - 4 * X^3 + 9 * X^2 - 5 * X
println("delta = ", delta)
# check primitive n: gcd of n_j over Q[k,X] is 1
println("gcd of iib n_j: ", reduce(gcd, iib[18:23]))
# E: compare as a projective cubic in D (iib_E = q * own_E with q rational in k, X?)
crossok = all(iib[i] * own[j] == iib[j] * own[i] for i in 1:4 for j in 1:4)
println("E cubics proportional over Q(k,X): ", crossok)
for i in 1:4
    g = gcd(iib[i], own[i])
    println("E$(i-1): iib/g = ", divexact(iib[i], g), "   own/g = ", divexact(own[i], g))
end
println("own degrees of E_i in (k,X): ", [(degree(own[i], 1), degree(own[i], 2)) for i in 1:4])
