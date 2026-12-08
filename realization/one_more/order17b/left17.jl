# left17.jl: opening (10,0) for order 17: Z = {2,...,11}, F_7 = K^Z, three live stages 12, 13, 14 of order 7 with the functionals delta_w1, delta_w2, delta_w3.  Unit d = c_4 = c_5.
# Unknowns z[1:9] = k, x8, e, al, be, ga, w1, w2, w3.  The three functionals of order 6 span Z6 = <I_w1, I_w2 - al delta_w1, I_w3 - be delta_w1 - ga delta_w2>.
# Six equations: Z6 acts on B_5 = ker(nu_7, nu_8) with J nilpotent and J, t triangular in a common flag.
include("o16.jl"); include("lm.jl")
apv(nu, f) = sum(nu[i]*f[i] for i in eachindex(f))
"kernel of rows M (r x n) as coefficient vectors, pivots by value"
function kern(M0::Matrix{T}) where T
    M = copy(M0); r, n = size(M); piv = Int[]
    for k in 1:r; m = 0.0; pi = pj = 0; s = [maximum(abs.(val.(M0[i,:]))) for i in 1:r]
        for j in 1:n; j in piv && continue; a = abs(val(M[k,j])); a > m && (m = a; pj = j); end; m > 0 || throw(SingularException(k)); push!(piv, pj); q = inv(M[k,pj]); M[k,:] *= q
        for i in 1:r; i == k && continue; f = M[i,pj]; M[i,:] -= f*M[k,:]; end; end
    [ (v = zeros(T, n); v[l] = one(T); for k in 1:r; v[piv[k]] = -M[k,l]; end; v) for l in 1:n if !(l in piv)]
end
function nu78(k::T, x8::T, e::T) where T          # values on t^0..t^9 is not needed here: on t^1..t^5
    a = k^3*(6k^2-15k+10); n7 = T[k^j-a for j in 1:5]; q = T[0,-1,1]; u4 = pmul(T[-k,1], pmul(q, T[-1,2])); A = Jp(u4); B = sh(u4, x8); ker = kern(permutedims(hcat(A[2:6], B[2:6])))     # functionals that kill J u4 and (t-x8)u4
    # nu_8 = first + e * second in the quotient by nu_7 (nu_7 is in this space): choose two elements, orthogonal to nu_7 in position of its largest entry
    c = gsolve(reduce(hcat, ker), reshape(n7, 5, 1))[:,1]; p = argmax(abs.(val.(c))); o = [i for i in 1:3 if i != p]; n7, ker[o[1]]+e*ker[o[2]], u4, a
end
Ivn(x, n) = [x^(j+1)/(j+1) for j in 1:n]; Evn(x, n) = [x^j for j in 1:n]
function mats(z::Vector{T}) where T
    k, x8, e, al, be, ga, w1, w2, w3 = z; n7, n8, u4, a = nu78(k, x8, e); B5 = kern(permutedims(hcat(n7, n8))); Z6 = [Ivn(w1, 6), Ivn(w2, 6)-al*Evn(w1, 6), Ivn(w3, 6)-be*Evn(w1, 6)-ga*Evn(w2, 6)]; ap5(v, f) = sum(v[i]*f[i] for i in 1:5); apJ(v, f) = sum(v[i+1]*f[i]/(i+1) for i in 1:5); apt(v, f) = sum(v[i+1]*f[i] for i in 1:5)
    P0 = T[ap5(v, f) for f in B5, v in Z6]; PJ = T[apJ(v, f) for f in B5, v in Z6]; PT = T[apt(v, f) for f in B5, v in Z6]; s = gsolve(P0, hcat(PJ, PT)); s[:,1:3], s[:,4:6], Z6, n7, n8, u4, a, B5      # columns: J* zeta_i = sum_l s_li zeta_l
end
function eqL(z::Vector{T}) where T
    j, m = mats(z); j *= 5; j2 = j*j; q = argmax(abs.(val.(j2))); a = j2[q]; T[tr(j), tr(j2), tr(j2*j), tr(j2*m), tr(j*m), dot(j2[q[1],:], m*j[:,q[2]])/a]
end
if abspath(PROGRAM_FILE) == @__FILE__
    seed, Tm, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); io = open(out, "w"); t0 = time(); n = c = 0
    while time()-t0 < Tm; global n, c; n += 1; r(s) = .5+s*randn(rng); z = [r(.6), r(.8), randn(rng), .3randn(rng), .3randn(rng), .3randn(rng), r(.8), r(.8), r(.8)]; z, f = lm(eqL, z, it=150); f < 1e-10 || continue; w = [0; 1; z[[1;7;8;9]]]; g = minimum(abs(w[i]-w[l]) for i in 1:6 for l in 1:i-1); g > 1e-3 && maximum(abs.(z)) < 1e3 || continue; j, m = mats(z); j2 = j*j; c += 1
        S = schur(m); println(io, join(z, " ")); c <= 12 && println("z ", round.(z, sigdigits=5), " res ", round(f, sigdigits=2), " |j2| ", round(norm(j2), sigdigits=2), " nodes ", round.(eigvals(m), digits=5)); end
    println("starts ", n, " solutions ", c)
end
