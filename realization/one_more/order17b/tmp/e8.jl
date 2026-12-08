# first stage of order 8 after al = 3 live stages of order 7, left types (9,1) and (8,2): nodes y with a functional on V_8 that kills J U_7 and (t-y) U_7
include("../half91.jl"); setprecision(BigFloat, 400); using LinearAlgebra
function roots8(L)
    n = length(L); co(f, k) = k+1 <= length(f) ? f[k+1] : big(0.); A = [co(Jp(f), k) for f in L, k in 1:8]; B = [co([big(0.);f], k) for f in L, k in 1:8]; C = [co(f, k) for f in L, k in 1:8]
    dt(y) = det(vcat(A, B-y*C)); ys = [big(k)/7 for k in -3:n-3]; V = [y^k for y in ys, k in 0:n]; p = V\dt.(ys); q = Float64.(p/maximum(abs.(p))); q, eigvals(Float64.(p[1:n]/p[n+1] |> x -> (M = zeros(BigFloat, n, n); for i in 2:n; M[i,i-1] = 1; end; M[:,n] = -x; M)))
end
g = MersenneTwister(3); r() = big(rand(g, 100:900))/1000
for k in 1:4; u = [r()*1.1, 1.3*r(), r(), r()+.1, r()]; try nod, t, O = left91(u); L = U7t(nod, t); q, z = roots8(L); println("(9,1) nodes ", round.(Float64.(nod), digits=5), " t ", round.(Float64.(t), sigdigits=3), " dim ", length(L), " poly ", round.(q, sigdigits=4), " roots ", round.(z, digits=5)) catch e; println(e) end; end
for k in 1:4; u = [r(), r(), r()-.5, r()+.1, r(), r()-.5]; nod, P, Q = leftlive(u, 1+k%2); L = U7(nod, P, Q); q, z = roots8(L); println("(8,2) nodes ", round.(Float64.(nod), digits=5), " dim ", length(L), " poly ", round.(q, sigdigits=4), " roots ", round.(z, digits=5)); end
