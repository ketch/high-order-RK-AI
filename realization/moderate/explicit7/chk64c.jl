# julia chk64b.jl: order 24 with 64 stages: after the opening, stages of orders 8, 9, 9 with given nodes, then all nodes for which a stage of order 10 exists (it has no parameter), again for the next two (NOTES.md, Section 6)
include("red12.jl")
setprecision(400); const B = BigFloat; const c = Ctx(B, 13); const D = 11; const TM = c.TM[1:D, 1:D]; const JM = c.JM[1:D, 1:D]; f4(x) = join([@sprintf("%.6f%+.1ei", real(z), imag(z)) for z in x], "  ")
cols(M, tol=B(10)^-40) = (L = orthcols([M[:, k] for k in axes(M, 2)], tol); isempty(L) ? zeros(B, size(M, 1), 0) : hc(L))
rest(Q, n, sd) = (k = size(Q, 2); gs(hcat(Q, B.(randn(MersenneTwister(sd), size(Q, 1), n-k))))[:, k+1:end])
function cutall!(U, H, g); for j in 7:H; V = U[j]; size(V, 2) == 0 && continue; w = V'*g; norm(w) < B(10)^-40 && continue; U[j] = size(V, 2) == 1 ? V[:, 1:0] : V*rest(reshape(unit(w), :, 1), size(V, 2), 3); end; end
cons(U, H, y) = U[H]'*hcat(JM*U[H-1], TM*U[H-1] .- y .* U[H-1])
"stage of order H with node y: functional in U(H) orthogonal to the conditions; number of free directions"
function stage!(U, H, y, tol=B(10)^-40); Q = cols(cons(U, H, y), tol); n = size(U[H], 2); k = n-size(Q, 2); k == 0 && error("no functional"); g = unit(U[H]*(rest(Q, n, 7)[:, 1])); cutall!(U, H, g); k; end
function detp(U, H, sd); n = size(U[H], 2); m = 2size(U[H-1], 2); C = B.(randn(MersenneTwister(sd), m, n)); X = [B(j)/(n+1)-B(1)/3 for j in 0:n]; V = [x^k for x in X, k in 0:n]; V \ [det(cons(U, H, x)*C) for x in X]; end
"all y for which the conditions have rank < dim U(H): common zeros of two determinants"
function allnodes(U, H)
    a = detp(U, H, 1); b = detp(U, H, 2); n = length(a)-1; m = maximum(abs, a); while abs(a[n+1]) < B(10)^-50*m; n -= 1; end; M = zeros(n, n); for i in 1:n; i > 1 && (M[i, i-1] = 1); M[i, n] = -Float64(a[i]/a[n+1]); end; L = Complex{B}[]
    for z0 in eigvals(M); z = Complex{B}(z0); ev(p, z) = (s = zero(z); for k in length(p):-1:1; s = s*z+p[k]; end; s); d = [k*a[k+1] for k in 1:length(a)-1]; for _ in 1:60; f = ev(a, z); g = ev(d, z); abs(g) == 0 && break; z -= f/g; end; abs(ev(b, z))/maximum(abs, b) < B(10)^-25 && all(abs(z-w) > 1e-12 for w in L) && push!(L, z); end; L
end
for op in (5, 2), sd in 1:2
    O = opening(c, op); Y = [rand(MersenneTwister(sd), 3) .* 1.2; ]; Y = B.(round.(Y, digits=3)); U = Dict(7 => O.S7[1:D, :], 8 => O.S8[1:D, :], 9 => O.S9[1:D, :], 10 => cols(Matrix{B}(I, D, D) .- (e = unit(basis(zero(B), c.N, B)[1:D]); e*e'), B(10)^-30)); dm() = [size(U[j], 2) for j in 7:10]; w = opdata(B, op); pw = [(w[2]+s*sqrt(Complex(w[2]^2-4w[3])))/2 for s in (1, -1)]; println("opening $op, p, w ", f4(pw), "; nodes of 16', 17', 18' ", Float64.(Y), " dims ", dm()); used = B.(Y); for (H, y) in zip((8, 9, 9), Y); stage!(U, H, y); end; println("  dims ", dm())
    for t in 1:3
        for y in (B(0), B("0.7123"), B("-0.31"), used...); println("     y ", Float64(y), ": singular values of the conditions ", join([@sprintf("%.0e", x) for x in svdvals(Float64.(cons(U, 10, y)))], " ")); end; println("     determinant, coefficients from degree 0: ", join([@sprintf("%.0e", x) for x in detp(U, 10, 1)], " ")); L = allnodes(U, 10); println("  stage $t of order 10: nodes ", f4(L)); R = [real(z) for z in L if abs(imag(z)) < 1e-30 && abs(z) > 1e-12 && all(abs(z-u) > 1e-12 for u in used)]; println("     not 0 and not used in this level: ", Float64.(R)); isempty(R) && break; k = stage!(U, 10, R[1], B(10)^-20); push!(used, R[1]); println("     node $(Float64(R[1])), free directions $k, dims ", dm()); flush(stdout)
    end
end
