# Rational reconstruction of N(D) = Norm(tau)/Norm(tau - lam) from sampled values, factorization of
# numerator and denominator, comparison with the ChatGPT eliminant.
# usage: julia recon.jl p eliminantfile nholdout samplefiles...
using Nemo
p = parse(Int, ARGS[1]); elimf = ARGS[2]; nhold = parse(Int, ARGS[3]); files = ARGS[4:end]
F = Nemo.Native.GF(p)
R, x = polynomial_ring(F, "D")
pts = Dict{Int,Int}()
for fn in files, ln in eachline(fn)
    a, b = split(ln)
    pts[parse(Int, a)] = parse(Int, b)
end
ks = sort(collect(keys(pts)))
N = length(ks) - nhold
println("distinct samples ", length(ks), "; used ", N, "; holdout ", nhold)
xs = [F(k) for k in ks[1:N]]; ys = [F(pts[k]) for k in ks[1:N]]
t0 = time()
# product tree for M = prod (x - xi) and interpolation via Nemo if available
V = interpolate(R, xs, ys)
println("interpolated, degree ", degree(V), " in ", round(time() - t0, digits = 1), " s"); flush(stdout)
function prodtree(xs)
    lv = [x - xi for xi in xs]
    while length(lv) > 1
        lv = [i < length(lv) ? lv[i] * lv[i+1] : lv[i] for i in 1:2:length(lv)]
    end
    lv[1]
end
M = prodtree(xs)
# maximal-quotient rational reconstruction
r0, r1 = M, V
s0, s1 = zero(R), one(R)
best = (-1, r1, s1)
steps = 0
# r_{i-1} = q_i r_i + r_{i+1}; s_i V = r_i mod M; deg r_i + deg s_i = N - deg q_i,
# so the candidate is the divisor pair (r_i, s_i) at the step with the largest quotient.
while !iszero(r1)
    q, r = divrem(r0, r1)
    if degree(q) > best[1]
        global best = (degree(q), r1, s1)
    end
    global r0, r1 = r1, r
    global s0, s1 = s1, s0 - q * s1
    global steps += 1
end
dq, a, b = best
println("MQRR: max quotient degree ", dq, " after ", steps, " steps; deg num ", degree(a), ", deg den ", degree(b),
        "; time ", round(time() - t0, digits = 1), " s")
g = gcd(a, b)
a = divexact(a, g); b = divexact(b, g)
lb = leading_coefficient(b); a = a * inv(lb); b = b * inv(lb)
# holdout check
okh = 0
for k in ks[N+1:end]
    xv = F(k); yv = F(pts[k])
    if !iszero(b(xv)) && a(xv) * inv(b(xv)) == yv
        global okh += 1
    end
end
println("holdout agreement ", okh, " / ", nhold, "; deg num + deg den = ", degree(a) + degree(b), " < N = ", N)
# factor
function showfac(nm, h)
    fh = factor(h)
    lst = sort([(degree(f), e) for (f, e) in fh])
    println(nm, " degree ", degree(h), " factors (degree, multiplicity): ", lst)
    fh
end
fa = showfac("numerator", a)
fb = showfac("denominator", b)
# eliminant mod p
coefs = [parse(BigInt, strip(l)) for l in eachline(elimf) if !isempty(strip(l))]
Fm = sum(F(coefs[i]) * x^(i - 1) for i in 1:length(coefs))
Fm = Fm * inv(leading_coefficient(Fm))
println("ChatGPT F: degree ", degree(Fm), " mod p; squarefree ", degree(gcd(Fm, derivative(Fm))) == 0)
showfac("ChatGPT F", Fm)
# valuation of numerator along F
v = 0; aa = a
while iszero(rem(aa, Fm))
    global aa = divexact(aa, Fm); global v += 1
end
println("F divides numerator to exact power ", v, "; gcd(F, denominator) degree ", degree(gcd(Fm, b)))
small = Dict("D-1" => x - 1, "2D^2+3D+2" => 2x^2 + 3x + 2, "sextic" => 36x^6 - 60x^5 - 39x^4 + 20x^3 + 321x^2 - 470x + 200, "D" => x)
for (nm, h) in small
    vv = 0; aa2 = a
    while iszero(rem(aa2, h))
        aa2 = divexact(aa2, h); vv += 1
    end
    vb = 0; bb2 = b
    while iszero(rem(bb2, h))
        bb2 = divexact(bb2, h); vb += 1
    end
    println("factor ", nm, ": order in numerator ", vv, ", in denominator ", vb)
end
rest = aa
println("numerator with F removed: degree ", degree(rest))
open("recon_num_$(p).txt", "w") do io
    for i in 0:degree(a)
        println(io, lift(coeff(a, i)))
    end
end
open("recon_den_$(p).txt", "w") do io
    for i in 0:degree(b)
        println(io, lift(coeff(b, i)))
    end
end
println("wrote recon_num_$(p).txt and recon_den_$(p).txt")
