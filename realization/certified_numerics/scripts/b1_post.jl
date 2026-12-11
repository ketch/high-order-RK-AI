# b1_post.jl SYSFILE POINTSFILE EFILE : per-box evaluation of the extra polynomials of a branch-1 system
# on the certified boxes written by solve_cert.jl, and comparison of the b-coordinates of the boxes on
# which the remaining generator is not excluded (candidates) with the roots of e(b) and of its factors.
# Classification of a certified box:
#   "out"  : some extra generator (W, Ds, Es, Xr or V not in the square system) excludes 0 on the box,
#            so the box contains no zero of the full system  [NC]
#   "deg"  : not "out", and one of c, Y, Y-c, lcD ... is not excluded (could be a degenerate point)
#   "cand" : not "out", and all nonvanishing factors exclude 0 (an admissible point if the extra
#            generators vanish there, which numerics cannot prove)
using Printf
include(joinpath(@__DIR__, "certlib.jl"))
haskey(ENV, "CERT_PREC") && (PREC[] = parse(Int, ENV["CERT_PREC"]))   # must be at least the precision of the points file
sysfile, ptsfile, efile = ARGS
lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), "#"), readlines(sysfile))
vars = String.(split(strip(split(lines[1], ":")[2])))
gens = Tuple{String,SPoly}[]; nonz = Tuple{String,SPoly}[]
for l in lines[2:end]
    nm, ex = split(l, ":"; limit=2); nm = strip(nm)
    startswith(nm, "extra") || continue
    p = parse_poly(ex, vars)
    nm2 = replace(nm, "extra_" => "")
    if nm2 in ("W", "Ds", "Es", "Xr", "V")
        push!(gens, (nm2, p))
    else
        push!(nonz, (nm2, p))
    end
end
pts = Vector{Vector{Complex{BigFloat}}}(); rad = BigFloat[]
setprecision(BigFloat, PREC[]) do
    for l in readlines(ptsfile)
        f = split(l)
        v = parse.(BigFloat, f)
        push!(pts, [Complex(v[2i-1], v[2i]) for i in 1:length(vars)]); push!(rad, v[end])
    end
end
ib = findfirst(==("b"), vars)
# e(b): integer coefficients in ascending order of degree (format of b1_combine.py)
ecoef = parse.(BigInt, split(strip(read(efile, String))))
epoly = SPoly(ecoef, reshape(collect(0:length(ecoef)-1), :, 1))
cls = String[]; nout = 0
open(ptsfile * ".classified", "w") do io
    for (k, x) in enumerate(pts)
        r = rad[k]
        outs = [nm for (nm, p) in gens if excludes_zero(eval_on_box(p, x, r))]
        zs = [nm for (nm, p) in nonz if !excludes_zero(eval_on_box(p, x, r))]
        c = !isempty(outs) ? "out" : (!isempty(zs) ? "deg" : "cand")
        push!(cls, c)
        ev = eval_on_box(epoly, [x[ib]], r)
        @printf(io, "%4d %-4s b=%s%+.6ei  out_by=%s  zero_not_excluded=%s  e(b)_excludes_0=%s\n", k, c,
                string(Float64(real(x[ib]))), Float64(imag(x[ib])), join(outs, ","), join(zs, ","), excludes_zero(ev))
    end
end
println("boxes: ", length(pts), "; out: ", count(==("out"), cls), "; degenerate-possible: ", count(==("deg"), cls),
        "; candidates: ", count(==("cand"), cls))
cand = findall(==("cand"), cls)
ub = Int[]
for k in cand
    any(abs(pts[k][ib] - pts[w][ib]) < 1e-30 for w in ub) || push!(ub, k)
end
println("distinct b-values among candidates: ", length(ub))
nz = count(k -> !excludes_zero(eval_on_box(epoly, [pts[k][ib]], rad[k])), ub)
println("candidate b-values at which e(b) does not exclude 0 on the box (consistent with e(b) = 0): ", nz,
        "; at which e(b) excludes 0: ", length(ub) - nz)
