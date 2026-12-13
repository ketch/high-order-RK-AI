# Values of H(k0) = Res_x(C(k0,x), disc_c Phi(k0,x,c)) mod p at k0 = kstart..kstop-1, where
#   Phi(c) = sum_j KC[j] m_{j-1}(v(k0,x)) c^(j-1),  m = raw signed cofactors of Q_2(v).
# Formal degrees: 29 in x for C, 480 in x for the discriminant; points where either degree drops,
# or where too few x-points have a nonzero leading scale coefficient, are recorded as skipped.
# usage: julia hloop.jl p kstart kstop polyfile outfile
include("common_modp.jl")
const p = parse(Int, ARGS[1]); const k1 = parse(Int, ARGS[2]); const k2 = parse(Int, ARGS[3])
qs = readqpolys(ARGS[4])
const Cm = modmat(qs[1], p); const Vm = [modmat(qs[1+i], p) for i in 1:5]
@assert size(Cm) == (49, 30) "C bidegree $(size(Cm))"
const F = Nemo.Native.GF(p)
const Fx, X = polynomial_ring(F, "x")
const NX = 481
out = open(ARGS[5], "w")
t0 = time()
for k0 in k1:(k2-1)
    C0 = evalk_int(Cm, k0, p)
    if C0[30] == 0; println(out, k0, " skip lcC"); continue; end
    vk = [evalk_int(Vm[i], k0, p) for i in 1:5]
    xs = Int[]; ds = Int[]
    xv = 0
    while length(xs) < NX && xv < p
        f = [horner_int(vk[i], xv, p) for i in 1:5]
        m = cofactors_int(f, p)
        a = [mod(KC[j] * m[j], p) for j in 1:7]
        if a[7] != 0
            push!(xs, xv); push!(ds, disc_int(a, p))
        end
        xv += 1
    end
    if length(xs) < NX; println(out, k0, " skip few"); continue; end
    D0 = interpolate(Fx, [F(x) for x in xs], [F(d) for d in ds])
    if degree(D0) != 480; println(out, k0, " skip degD ", degree(D0)); continue; end
    C0p = Fx([F(c) for c in C0])
    r = resultant(C0p, D0)
    println(out, k0, " ", Int(r.data))
    if k0 == k1 + 9; println(stderr, "10 points in ", time() - t0, " s"); flush(stderr); end
end
close(out)
println(stderr, "done in ", time() - t0, " s")
