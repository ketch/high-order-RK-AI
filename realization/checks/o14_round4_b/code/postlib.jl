# shared helpers for post-processing (checker B)
function readnodes(files)
    good = Dict{Int,Vector{BigInt}}(); bad = Dict{Int,Int}()
    for fn in files, l in eachline(fn)
        s = split(l)
        w = parse(Int, s[1]); st = parse(Int, s[2])
        if st == 0
            good[w] = parse.(BigInt, s[3:end])
        else
            bad[w] = st
        end
    end
    good, bad
end

# rational reconstruction: given polynomial a mod M, find (n,d) with deg n <= N, deg d <= D, n = a d mod M
function ratrec(a, M, N)
    r0, r1 = M, mod(a, M)
    t0, t1 = zero(a), one(a)
    while degree(r1) > N
        q, r = divrem(r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, t0 - q * t1
    end
    lc = leading_coefficient(t1)
    return r1 * inv(lc), t1 * inv(lc)
end

ordat(P, x0) = (k = 0; Q = P; R = parent(P); X = gen(R);
                while !iszero(Q) && iszero(Q(x0)); Q = divexact(Q, X - x0); k += 1; end; k)

function factstr(P)
    fac = factor(P)
    parts = String[]
    for (q, e) in fac
        push!(parts, degree(q) <= 4 ? "($(q))^$e" : "(deg $(degree(q)))^$e")
    end
    join(parts, " * ")
end

function recon(R, X, xs, vals, name)
    n0 = 300
    M = prod(X - xs[i] for i in 1:n0)
    a = interpolate(R, xs[1:n0], vals[1:n0])
    A, B = ratrec(a, M, 125)
    okd = degree(B) <= 125
    okx = all(A(xs[i]) == vals[i] * B(xs[i]) for i in (n0 + 1):min(n0 + 400, length(xs)))
    Fp = base_ring(R)
    println("[M] $name = A/B: deg A = $(degree(A)), deg B = $(degree(B)) (bound 125), checked on further nodes: $(okd && okx)")
    println("    ord_0 A = $(ordat(A, Fp(0))), ord_1 A = $(ordat(A, Fp(1))), ord_0 B = $(ordat(B, Fp(0))), ord_1 B = $(ordat(B, Fp(1)))")
    (okd && okx) || error("normalizer reconstruction failed")
    A, B
end
