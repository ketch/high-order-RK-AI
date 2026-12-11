# cmp_orders.jl: phi(e^2 m^5) computed in the two orders (m first: cert_me25; e first: cert_em) must be equal
# (a consequence of commuting M_Y, M_c, M_b; also a consistency check of the arithmetic).
include(joinpath(@__DIR__, "bbcert.jl"))
using .BB, Serialization
a = deserialize("vec_me_e2_m5.jls"); b = deserialize("vec_em_e2_m5.jls")
println("phi(e^2 m^5), orders me and em, equal: ", a.den == b.den && a.num == b.num, "; nonzero: ", !BB.iszeroqv(a))
c = deserialize("vec_me_e1_m6.jls")
println("phi(e m^6) nonzero: ", !BB.iszeroqv(c), " (", BB.nnz(c), " nonzero coordinates)")
