# Values of H_raw(k) = Res_x^{(29,480)}(C(k,x), D(k,x)) mod p at k = omega^i, i in [lo, hi) (k = 0 for i = -1).
# usage: julia hvals.jl remaining.json p omega lo hi out
include("modcommon.jl")
path = ARGS[1]; p, om, lo, hi = parse.(Int, ARGS[2:5]); out = ARGS[6]
S = mod_setup(path, p)
Fn = Nemo.Native.GF(p)
Fx, X = polynomial_ring(Fn, "x")
dense(f, dk, dx) = (A = zeros(Int, dk + 1, dx + 1);
    for (c, e) in zip(coefficients(f), exponent_vectors(f)); A[e[1]+1, e[2]+1] = Int(lift(ZZ, c)); end; A)
AC = dense(S.C, 48, 29)
@assert all(degree(mj, 1) <= 84 && degree(mj, 2) <= 48 for mj in S.m)
AM = [dense(mj, 84, 48) for mj in S.m]
function spec(A, k0)
    nk, nx = size(A)
    cs = zeros(Int, nx)
    for j in 1:nx
        acc = 0
        for i in nk:-1:1
            acc = mod(acc * k0 + A[i, j], p)
        end
        cs[j] = acc
    end
    return Fx([Fn(c) for c in cs])
end
open(out, "w") do io
    for i in lo:hi-1
        k0 = i < 0 ? 0 : Int(powermod(om, i, p))
        Cx = spec(AC, k0)
        ax = [KVEC[j] * spec(AM[j], k0) for j in 1:7]
        Dx = eval_cached(S.dsc, ax, Fx)
        @assert degree(Dx) <= 480
        r = formal_res(Cx, Dx, 29, 480)
        println(io, i, " ", k0, " ", lift(r), " ", degree(Cx), " ", degree(Dx))
    end
end
