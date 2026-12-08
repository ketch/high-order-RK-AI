# build39.jl IN LINE OUT DIGITS [SEED]: explicit tableau with 39 stages from a line "cs pm d x3 x4 c D y1" of find39.jl.  NOTES.md
const OPT = copy(ARGS); const DIG = parse(Int, OPT[4]); include("blib.jl"); setprecision(BigFloat, ceil(Int, 3.33*(DIG+120)))
nwt(f, x) = (for _ in 1:400; h = big(10.0)^(-DIG÷2-30); d = f(x)*2h/(f(x+h)-f(x-h)); x -= d; abs(d) < big(10.0)^(-DIG-90) && return x; end; error("newton"))
include("leftA.jl"); Random.seed!(length(OPT) > 4 ? parse(Int, OPT[5]) : 1)
q = split(readlines(OPT[1])[parse(Int, OPT[2])]); cs, pm = round.(Int, parse.(Float64, q[1:2])); u = parse.(TB, q[3:7]); y1 = parse(TB, q[8]); LA = leftdata(cs); println("k ", Float64(LA.k), " x1 ", Float64(LA.x1), " x2 ", Float64(LA.x2), " x8 ", Float64(LA.x8))
ba(u) = base([u[1]*LA.x1, u[1]*LA.x2, u[2], u[3]], u[4], u[5]); g(u) = (S = ba(u); K = core(S, pm); [K.e5, K.Cd, fin(S, K, one(eltype(u))*y1).F]); u = refine(g, u, 3, DIG); S = ba(u); K = core(S, pm); W = fin(S, K, y1)
h = TB.([0.3, 0.7, 0.55, 0.4, 0.8]+0.2*rand(5)); w1, w2 = TB(0.2+0.2rand()), TB(0.75+0.3rand()); RA, Wr, fu, yr, inf = righthalf18(S, W, h, w1, w2); F = dualpol(Wr, fu, 8)
A1, c1 = leftA(LA, u[2], u[3], u[1]); nl = length(c1); A, b, c, = joinhalves(A1, c1, [1; nl-3:nl], RA, F, yr; kmax=9); report(A, b, c, 2:14)
fm(x) = Printf.format(Printf.Format("%.$(DIG)e"), x); store(OPT[3], A, b, ["explicit Runge-Kutta method, $(length(b)) stages, order 18 (all rooted trees), numerical, $DIG digits", "two-ended: left end of type T' over II alpha F4, right end I alpha (realization/moderate/explicit18two)", "cs pm = $cs $pm; d x3 x4 c D y1 = "*join(fm.([u; y1]), " "), "hidden r2 r3 x6 x8 x10 w' w'' = "*join(fm.([h; w1; w2]), " ")], DIG)
