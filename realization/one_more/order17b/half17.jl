# half17.jl: left stages 1..14 (unit d) with Lemma A, A included; the opening equation n^2 in F_6 (three rows, two mixings: one equation), and the mixings th4 (stages 4, 5), th6 (stages 6, 7)
include("left17.jl")
function open14(z::Vector{T}, al2=T(1)/3; full=true) where T
    k, x8, e, al, be, ga, w1, w2, w3 = z; j, m, Z6, n7, n8, u4, a, B5 = mats(z); o = one(T); zz = zero(T); d = o
    H = Half{T}(T[zz,al2*d,d/2,d,d], [99,4,3], [T[o,zz,zz,zz,zz], T[zz,zz,zz,zz,o], T[d/6,zz,2d/3,d/6,zz]], [T[q == 0 ? o : zz for q in 0:TOPK], Ev(d), Iv(d)], [T[], T[al2*d], T[d/2-d/(8al2), d/(8al2)], T[d+d/(2al2)-2d, -d/(2al2), 2d], T[d/6,zz,2d/3,d/6]], 0.0); rs = Float64[]; js = Float64[]; ad(a...) = (H.res = 0.; add!(H, a..., true); push!(rs, H.res); push!(js, JORD[]))
    ad(4, k, Dv(d,1)+(d-k)/k*D0(T,1)); ad(5, k, Ev(k)-a*Ev(d)); ad(5, x8, T[zz; n8; zeros(T, TOPK-5)]); F = [Iv(w1), Iv(w2)-al*Ev(w1), Iv(w3)-be*Ev(w1)-ga*Ev(w2)]; j2 = j*j; q = argmax(abs.(val.(j2))); ek = T[i == q[2] for i in 1:3]; f = T[i == q[1] for i in 1:3]; V = [j2*ek, j*ek, ek]; U = [f, j'*f, j2'*f]; mu = [dot(U[i], m*V[i])/dot(U[i], V[i]) for i in 1:3]
    for i in 1:3; v = V[i]/maximum(abs.(val.(V[i]))); ad(6, mu[i], sum(v[l]*F[l] for l in 1:3)); end
    for w in (w1, w2, w3); ad(7, w, Ev(w)); end; H, rs, mu, js
end
"rows zeta of the stages 9, 10, 11 applied to n^2, and the two mixing columns"
function nsq(H::Half{T}) where T
    n = T[i > 2 ? H.A[i][2] : zero(T) for i in 1:11]; R = [pad(H.rows[r], 11) for r in eachindex(H.ord) if H.ord[r] == 6]; R = [r/maximum(abs.(val.(r))) for r in R]; n = n/maximum(abs.(val.(n))); v = T[sum(r.*n.*n) for r in R]; M = T[r[5]*n[4]^2 for r in R], T[r[7]*(n[6]-n[7])^2 for r in R]; v, M[1], M[2]
end
function eqO(z::Vector{T}) where T
    H, = open14(z); v, a, b = nsq(H); nr(x) = x/sqrt(sum(abs2, val.(x))); v, a, b = nr(v), nr(a), nr(b); det(hcat(v, a, b))
end
eq7(z::Vector{T}) where T = T[eqL(z); eqO(z)]
if abspath(PROGRAM_FILE) == @__FILE__
    setprecision(BigFloat, 256); n = 0
    for l in readlines(ARGS[1])[1:parse(Int, ARGS[2])]; z = parse.(Float64, split(l)); b = BigFloat.(z); ok = false; for _ in 1:12; M = ForwardDiff.jacobian(eqL, b); d = -M'*((M*M')\eqL(b)); b += d; norm(d) < 1e-50 && (ok = true; break); end; ok || continue
        H, rs, mu, js = open14(b); M = Float64.(ForwardDiff.jacobian(eqL, b)); sv = svdvals(M[:,1:6]./maximum(abs.(M), dims=2)); println("nodes ", round.(Float64.(H.c[6:end]), digits=4), " consistency ", maximum(rs), " Jordan ", round.(js, sigdigits=1), " rows 12..14 on Z ", Float64(maximum(abs(H.rows[r][i]) for r in length(H.rows)-2:length(H.rows) for i in 1:11)), " sv given w ", round.(sv[[1,end]], sigdigits=2), " opening eq ", round(Float64(eqO(b)), sigdigits=3)); end
end
