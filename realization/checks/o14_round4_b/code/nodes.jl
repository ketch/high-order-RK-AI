# Node values of the A2 same-point norms modulo p (checker B, independent code).
# Usage: julia nodes.jl p first last outfile
# For each node w in [first,last) writes
#   w status nhf nhg NQc NILc NIRc mix(z=1) mix(2) mix(3) mix(1/2) reg(1) reg(2) reg(3) reg(1/2)
# where all norms are products over the 40 moving points in the chart f1=g1=1:
#   nhf = prod h(f), nhg = prod h(g), NQc = prod Q(f,g,w), NILc = prod I_L, NIRc = prod I_R,
#   mix(z) = prod (Q h(f)^67 + z I_R h(g)^4),  reg(z) = prod (I_L h(f)^69 + z I_R h(g)^69).
# status: 0 ok; 1 chart fibre not of degree 40; 2 Y not separating / repeated; 3 singular point;
#         4 prefix denominator Res(D,E)*J4 vanishes at some point; 5 S(J^2 f) check failed (fatal)
using Nemo
include(joinpath(@__DIR__, "defs.jl"))
include(joinpath(@__DIR__, "fibre.jl"))

const HVEC = [1, 3, -4, 7, 13]
const YVEC = [5, -2, 9, 4, -7]

function node_values(Fp, p, w0int)
    w0 = Fp(w0int)
    r = fibre(Fp, w0, YVEC)
    r.status != 0 && return (r.status, nothing)
    fac = factor(r.m)
    out = ones(Int, 13)   # accumulate as Ints mod p
    vals = [one(Fp) for _ in 1:13]
    zs = [Fp(1), Fp(2), Fp(3), inv(Fp(2))]
    for (mk, e) in fac
        e == 1 || return (2, nothing)
        K, a = Nemo.Native.finite_field(mk, "a")
        cache = Dict{Rational{BigInt},typeof(K(0))}()
        conv(x) = get!(cache, x) do
            K(Fp(numerator(x)) * inv(Fp(denominator(x))))
        end
        c = [K(q) for q in r.coords]
        f = c[1:5]; g = c[6:10]
        w = K(w0int)
        hf = sum(HVEC[i] * f[i] for i in 1:5)
        hg = sum(HVEC[i] * g[i] for i in 1:5)
        Q, res = quartic_cut(f, g, w, conv)
        iszero(res) || return (5, nothing)
        SL = moments(g, 1 - w, conv)
        SR = moments(f, w, conv)
        RL = prefix_parts(SL, conv, det_field)
        RR = prefix_parts(SR, conv, det_field)
        (iszero(RL[2] * RL[3]) || iszero(RR[2] * RR[3])) && return (4, nothing)
        IL = RL[1] * inv(RL[2]^3 * RL[3]^15)
        IR = RR[1] * inv(RR[2]^3 * RR[3]^15)
        quants = [hf, hg, Q, IL, IR]
        A = Q * hf^67; Bm = IR * hg^4
        Cr = IL * hf^69; Dr = IR * hg^69
        for zz in zs
            push!(quants, A + K(lift(zz)) * Bm)
        end
        for zz in zs
            push!(quants, Cr + K(lift(zz)) * Dr)
        end
        for k in 1:13
            nv = norm(quants[k])
            vals[k] *= Fp(BigInt(coeff(nv, 0)))
        end
    end
    return (0, vals)
end

function main()
    p = parse(Int, ARGS[1]); first = parse(Int, ARGS[2]); last = parse(Int, ARGS[3]); out = ARGS[4]
    Fp = Nemo.Native.GF(p)
    open(out, "a") do fh
        for w in first:(last - 1)
            w in (0, 1) && continue
            st, vals = node_values(Fp, p, w)
            if st == 5
                println(fh, "$w 5"); flush(fh); error("S(J^2 f) = 0 check failed at w=$w")
            end
            if st != 0
                println(fh, "$w $st")
            else
                println(fh, "$w 0 " * join([string(lift(v)) for v in vals], " "))
            end
            flush(fh)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
