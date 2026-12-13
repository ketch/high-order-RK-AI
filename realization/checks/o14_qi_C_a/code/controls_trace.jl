# Positive and negative controls for the own trace code (src.jl) at points recorded by ChatGPT:
# round 5 (I-alpha point on the degree-422 orbit, tau = 0 expected), round 3 (I-alpha place
# (1009, 2, 802) with scale 320, tau != 0 expected), round 6 fibre.py (I-beta and II-alpha points
# with tau = 0 expected). The residues are ChatGPT's (cgpt/order14-24/round5.md, bb/round6/README.md).
include(joinpath(@__DIR__, "src.jl"))
function evalpoly(cs, x)
    r = zero(x)
    for k in length(cs):-1:1
        r = r * x + cs[k]
    end
    r
end
function ia_point(p, D0, T0, c0)
    F = Nemo.Native.GF(p)
    D, T, c = F(D0), F(T0), F(c0)
    s, be, n = ia_source(D, T)
    P, Q = scale_polys(D, T, s, be, n)
    st, tau, _ = trace_at(D, T, c, s, be, n)
    println("I-alpha p=$p D=$D0 T=$T0 c=$c0: P(c)=", evalpoly(P, c), " Q(c)=", evalpoly(Q, c), " status ", st, " tau=", tau)
    # scale gcd
    R, x = polynomial_ring(F, "c")
    g = gcd(R(P), R(Q))
    println("   gcd(P,Q) = ", g)
end
function bwd_point(state, p, a0, D0, c0)
    F = Nemo.Native.GF(p)
    a, D, c = F(a0), F(D0), F(c0)
    T, s, be, n, v = bwd_source(state, a, D)
    P, Q = scale_polys(D, T, s, be, n)
    st, tau, _ = trace_at(D, T, c, s, be, n)
    R, x = polynomial_ring(F, "c")
    println("$state p=$p a=$a0 D=$D0 c=$c0: T=$T P(c)=", evalpoly(P, c), " Q(c)=", evalpoly(Q, c), " status ", st, " tau=", tau, " gcd(P,Q)=", gcd(R(P), R(Q)))
end
ia_point(1000003, 522782, 50292, 667878)    # expected: P = Q = 0, tau = 0
ia_point(1009, 2, 802, 320)                 # expected: P = Q = 0, tau != 0
bwd_point(:Ib, 1000033, 717269, 923649, 499181)   # expected tau = 0
bwd_point(:IIa, 1000033, 180004, 48245, 388280)   # expected tau = 0
