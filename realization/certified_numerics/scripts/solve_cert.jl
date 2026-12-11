# solve_cert.jl SYSFILE OUTPREFIX [start_system]
# SYSFILE: first line "vars: x y z", then one line per polynomial "name: <expanded polynomial>"
#          (integer coefficients, Singular syntax); optional lines "extra: <poly>" are NOT part of the
#          system; they are evaluated on the certified boxes (step 4).
# Steps: (1) HomotopyContinuation.jl solve (Float64 path tracking; the system's coefficients are
# rounded to Float64 here, which is harmless: only approximate zeros are needed);
# (2) Newton refinement in BigFloat on the exact system, complex Krawczyk test in Arb on the exact
# system, disjointness of the boxes; (3) optional HC.certify as a cross-check;
# (4) enclosure of each "extra" polynomial on each certified box.
using HomotopyContinuation, DynamicPolynomials, Printf
include(joinpath(@__DIR__, "certlib.jl"))

sysfile, outp = ARGS[1], ARGS[2]
startsys = length(ARGS) >= 3 ? ARGS[3] : "polyhedral"
lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), "#"), readlines(sysfile))
vars = String.(split(strip(split(lines[1], ":")[2])))
F = SPoly[]; names = String[]; extras = SPoly[]; enames = String[]
for l in lines[2:end]
    nm, ex = split(l, ":"; limit=2)
    if startswith(nm, "extra")
        push!(extras, parse_poly(ex, vars)); push!(enames, strip(nm))
    else
        push!(F, parse_poly(ex, vars)); push!(names, strip(nm))
    end
end
n = length(vars)
# optional 4th argument: comma-separated unknowns to replace by their reciprocals (chart of (P^1)^n)
if length(ARGS) >= 4 && !isempty(ARGS[4])
    idx = [findfirst(==(v), vars) for v in split(ARGS[4], ",")]
    F = [reverse_vars(p, idx) for p in F]
    extras = [reverse_vars(p, idx) for p in extras]
    vars = [j in idx ? vars[j] * "'" : vars[j] for j in 1:n]
    println("chart: reciprocal unknowns ", vars[idx])
end
@assert length(F) == n "square systems only (got $(length(F)) equations in $n unknowns)"
S = Sys(F, vars)
println("system: ", n, " unknowns; total degrees ", [totaldeg(p) for p in F],
        "; Bezout number ", prod(big.([totaldeg(p) for p in F])))

# --- HC
@polyvar zv[1:n]
function todp(p::SPoly)
    s = zero(zv[1]) * 0.0
    for i in eachindex(p.coeffs)
        s += Float64(p.coeffs[i]) * prod(zv[j]^p.exps[i, j] for j in 1:n)
    end
    s
end
sysHC = System([todp(p) for p in F]; variables=zv)
haskey(ENV, "CERT_PREC") && (PREC[] = parse(Int, ENV["CERT_PREC"]))
println("certification precision: ", PREC[], " bits")
hcfile = outp * "_hc.txt"
if isfile(hcfile)
    # reuse the approximate zeros of an earlier HC run (one per line: Re Im of each coordinate)
    sols = [begin v = parse.(Float64, split(l)); [complex(v[2i-1], v[2i]) for i in 1:n] end for l in readlines(hcfile)]
    println("approximate zeros read from ", hcfile, ": ", length(sols))
else
    t0 = time()
    res = startsys == "total" ? solve(sysHC; start_system=:total_degree, show_progress=false, threading=false) :
                                solve(sysHC; show_progress=false, threading=false)
    t_hc = time() - t0
    println(res)
    @printf("HC time %.1f s; paths %d\n", t_hc, length(path_results(res)))
    sols = solutions(res; only_nonsingular=false, only_finite=true)
    println("finite solutions (nonsingular + singular): ", length(sols), "; singular: ", nsingular(res),
            "; at infinity: ", nat_infinity(res))
    open(hcfile, "w") do io
        for z in sols
            println(io, join([string(real(c)) * " " * string(imag(c)) for c in z], " "))
        end
    end
end

# --- certify
t0 = time()
cert = Vector{Vector{Complex{BigFloat}}}(); radii = BigFloat[]; failed = Int[]
for (k, s) in enumerate(sols)
    x, conv = newton_refine(S, s; prec=PREC[], tol=big(2.0)^(-PREC[] ÷ 2))
    ok, r = conv ? krawczyk(S, x) : (false, big(0.0))
    if ok
        push!(cert, x); push!(radii, r)
    else
        push!(failed, k)
    end
end
bad = boxes_disjoint(cert, radii)
t_cert = time() - t0
@printf("Krawczyk: %d certified, %d failed; overlapping pairs %d; time %.1f s\n",
        length(cert), length(failed), length(bad), t_cert)
# Overlapping boxes: each box contains exactly one zero, but two overlapping boxes need NOT contain the
# same zero (the zero of one box need not lie in the other). Keep a subset (drop the second box of each
# overlapping pair) and check that it is pairwise disjoint: its size is a LOWER bound for the number of
# distinct zeros, which is all Corollary 3 needs. For a run used for a completeness claim (environment
# variable CERT_COMPLETENESS=1), any overlap among the kept boxes is an error.
dup = Set(b for (a, b) in bad)
keep = [i for i in eachindex(cert) if !(i in dup)]
bad2 = boxes_disjoint(cert[keep], radii[keep])
println("pairwise disjoint certified boxes kept: ", length(keep), " (lower bound for the number of distinct zeros; ",
        "kept boxes pairwise disjoint: ", isempty(bad2), ")")
if get(ENV, "CERT_COMPLETENESS", "0") == "1"
    isempty(bad2) || error("kept boxes overlap ($(length(bad2)) pairs): no completeness claim possible from this run")
    isempty(bad) || println("note: ", length(bad), " overlapping pairs were dropped; the count above is a lower bound only")
end

# --- HC's own certify (cross-check only)
try
    c = certify(sysHC, sols; show_progress=false, threading=false)
    println("HC.certify (Float64-rounded coefficients, cross-check only): ", c)
catch e
    println("HC.certify failed: ", e)
end

# --- extras
open(outp * "_boxes.txt", "w") do io
    println(io, "# vars: ", join(vars, " "), "  ; precision ", PREC[], " bits; one certified zero per line: radius, then Re Im of each coordinate")
    for i in keep
        print(io, Float64(radii[i]))
        for z in cert[i]
            print(io, " ", string(Float64(real(z))), " ", string(Float64(imag(z))))
        end
        println(io)
    end
end
for (nm, p) in zip(enames, extras)
    nz = 0; amb = Int[]
    for i in keep
        v = eval_on_box(p, cert[i], radii[i])
        excludes_zero(v) ? (nz += 1) : push!(amb, i)
    end
    println("extra ", nm, ": nonzero on ", nz, " boxes; zero not excluded on ", length(amb), " boxes")
end
# serialize high-precision points
open(outp * "_points.txt", "w") do io
    for i in keep
        println(io, join([string(real(z)) * " " * string(imag(z)) for z in cert[i]], " "), " ", string(radii[i]))
    end
end
println("done")
