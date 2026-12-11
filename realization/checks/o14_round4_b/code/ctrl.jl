# Positive control for the same-point norm (checker B): both cuts at the SAME end (left).
#   ctrl(z) = prod over moving points of (Q h(g)^65 + z I_L h(f)^2)   [section of bidegree (2,69)]
# Expected: Psi^ctrl_z = Pf^2 Pg^69 ctrl(z) has degree <= 11635 and gcd over z = NQ (degree 910),
# since NQ divides NIL (every zero of the quartic norm is also a zero of the left regular norm).
# Usage: julia ctrl.jl p first last outfile ; line: w status ctrl(1) ctrl(2) ctrl(3)
using Nemo
include(joinpath(@__DIR__, "defs.jl"))
include(joinpath(@__DIR__, "fibre.jl"))
const HVEC = [1, 3, -4, 7, 13]
const YVEC = [5, -2, 9, 4, -7]

function ctrl_values(Fp, w0int)
    r = fibre(Fp, Fp(w0int), YVEC)
    r.status != 0 && return (r.status, nothing)
    vals = [one(Fp) for _ in 1:3]
    for (mk, e) in factor(r.m)
        e == 1 || return (2, nothing)
        K, a = Nemo.Native.finite_field(mk, "a")
        conv(x) = K(Fp(numerator(x)) * inv(Fp(denominator(x))))
        c = [K(q) for q in r.coords]; f = c[1:5]; g = c[6:10]; w = K(w0int)
        hf = sum(HVEC[i] * f[i] for i in 1:5); hg = sum(HVEC[i] * g[i] for i in 1:5)
        Q, res = quartic_cut(f, g, w, conv)
        iszero(res) || return (5, nothing)
        RL = prefix_parts(moments(g, 1 - w, conv), conv, det_field)
        iszero(RL[2] * RL[3]) && return (4, nothing)
        IL = RL[1] * inv(RL[2]^3 * RL[3]^15)
        for (k, z) in enumerate(1:3)
            vals[k] *= Fp(BigInt(coeff(norm(Q * hg^65 + K(z) * IL * hf^2), 0)))
        end
    end
    (0, vals)
end

p = parse(Int, ARGS[1]); first = parse(Int, ARGS[2]); last = parse(Int, ARGS[3]); out = ARGS[4]
Fp = Nemo.Native.GF(p)
open(out, "a") do fh
    for w in first:(last - 1)
        st, v = ctrl_values(Fp, w)
        st == 5 && error("S(J^2 f) check failed at $w")
        println(fh, st == 0 ? "$w 0 " * join([string(lift(x)) for x in v], " ") : "$w $st")
        flush(fh)
    end
end
