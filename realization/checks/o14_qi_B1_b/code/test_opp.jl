# Control for opp.jl: compare the own reflected-plane test with the team's earlier implementation
# (realization/checks/cgpt_o14_round8_b/code/core.jl, copied to work/team_core.jl; team code, not ChatGPT's)
# at random rational inputs, exactly over Q. Output: logs/test_opp.log
include(joinpath(@__DIR__, "opp.jl"))
module Team
include(joinpath(@__DIR__, "..", "work", "team_core.jl"))
end
using Random
Random.seed!(20261213)
rq() = QQ(rand(-9:9), rand(1:7))
nagree = 0
for trial in 1:12
    c = rq(); iszero(c) && (c = QQ(3, 2))
    n = [rq() for _ in 1:6]
    D, T, s, be = rq(), rq(), rq(), rq()
    r = source_and_opposite(c, n, D, T, s, be)
    f = f_from_moments(c, n)
    md = Team.moment_data()
    ft = Team.f_from(c, Dict(j => n[j] for j in 1:6), md)
    samef = all(ft[i] == f[i] for i in 1:8) && all(iszero, f[9:10])
    z = 1 - c * T
    u = padd(Dop(z, f), pscl(s, f))
    tm = Team.opposite(f[1:8], u[1:8])
    ok = samef && (tm.tau == r.tau) && (tm.memb == r.memb)
    global nagree += ok
    println("trial ", trial, ": same f ", samef, ", rank ", r.rank, ", detH != 0 ", !iszero(r.detH), ", memb (own, team) ",
            (r.memb, tm.memb), ", tau equal ", tm.tau == r.tau, ", tau != 0 ", !iszero(r.tau))
end
println("agreement in ", nagree, " of 12 trials")
