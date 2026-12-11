# checker A: unit tests of certlib.jl (exact coefficients, negative tests, parser)
include(joinpath(@__DIR__, "scripts", "certlib.jl"))
using Arblib
println("== 1. integer -> Acb conversion at low precision keeps a rigorous enclosure")
for N in (big(2)^100 + 1, big(10)^40 + 7, -(big(3)^90) - 1)
    a = Acb(N; prec=64)
    exact = Acb(N; prec=512)
    println("N bits ", ndigits(N, base=2), ": radius ", Float64(Arblib.radref(Arblib.realref(a))), "; contains exact: ", Arblib.contains(a, exact))
end
println("== 2. x - (2^80+1): certified box must contain 2^80+1 and not 2^80")
S = Sys([parse_poly("x - 1208925819614629174706177", ["x"])], ["x"])   # 2^80+1
x, conv = newton_refine(S, [complex(2.0^80)]; prec=256, tol=big(2.0)^-128)
ok, r = krawczyk(S, x)
println("converged ", conv, " certified ", ok, " r ", Float64(r), " |x-(2^80+1)| ", Float64(abs(x[1] - (big(2)^80 + 1))), " |x-2^80| > r: ", abs(x[1] - big(2)^80) > r)
println("== 3. negative test: x^2-1 at xt = 0.5 (box would contain both zeros)")
S2 = Sys([parse_poly("x^2 - 1", ["x"])], ["x"])
ok, r = krawczyk(S2, [Complex{BigFloat}(big"0.5")])
println("certified (must be false): ", ok, " last r ", Float64(r))
println("== 4. negative test: double zero (x-1)^2 at xt = 1")
S3 = Sys([parse_poly("x^2 - 2*x + 1", ["x"])], ["x"])
ok, r = try krawczyk(S3, [Complex{BigFloat}(big"1.0")]) catch e; (string(typeof(e)), 0) end
println("result (must not be true): ", ok)
println("== 5. close zeros: (x-1)(x-1-10^-30) at both zeros, disjoint boxes")
S4 = Sys([parse_poly("1000000000000000000000000000000*x^2 - 2000000000000000000000000000001*x + 1000000000000000000000000000001", ["x"])], ["x"])
xs = Vector{Complex{BigFloat}}[]; rs = BigFloat[]
setprecision(BigFloat, 256) do
    for x0 in (big"1.0", big"1.0" + big"1e-30")
        x, conv = newton_refine(S4, [Complex{BigFloat}(x0 + big"1e-33")]; prec=256, tol=big(2.0)^-128)
        ok, r = krawczyk(S4, x); println("conv ", conv, " certified ", ok, " r ", Float64(r), " x-1 ", Float64(real(x[1]) - 1)); push!(xs, x); push!(rs, r)
    end
end
println("overlapping pairs (must be none): ", boxes_disjoint(xs, rs))
println("== 6. Krawczyk with a center far from the zero but box covering it: x^2+1 at xt = 0.9i")
S5 = Sys([parse_poly("x^2 + 1", ["x"])], ["x"])
ok, r = krawczyk(S5, [Complex{BigFloat}(big(0), big"0.9")])
println("certified ", ok, " r ", Float64(r))
println("== 7. parser: exact evaluation of every polynomial of the calibration files at integer points")
using Random
Random.seed!(1)
for f in ["calib/kindA2_Ia.sys", "calib/kindA2_IIa.sys", "calib/kindB_br1.sys", "calib/kindB_br2.sys"]
    lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), "#"), readlines(f))
    vars = String.(split(strip(split(lines[1], ":")[2])))
    open(replace(f, ".sys" => ".jlvals"), "w") do io
        for l in lines[2:end]
            nm, ex = split(l, ":"; limit=2)
            p = parse_poly(ex, vars)
            for t in 1:3
                pt = [big(rand(-50:50)) for _ in vars]
                v = sum(p.coeffs[i] * prod(pt[j]^p.exps[i, j] for j in eachindex(vars)) for i in eachindex(p.coeffs))
                println(io, strip(nm), " ", join(pt, ","), " ", v)
            end
        end
    end
    println("wrote ", replace(f, ".sys" => ".jlvals"))
end
