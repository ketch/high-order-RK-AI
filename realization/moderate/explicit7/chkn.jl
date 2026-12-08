# julia chkn.jl: the second triple (e = 11): the operator z on R = S6/JF, and the change of the spaces when n2 moves in the direction that the equations do not see
include("red12.jl")
setprecision(300); B = BigFloat; mk = [0.40431609357217096, 0.9101841595457592, 0.5648805469300239, 0.16532300996753557]; f1(x) = @sprintf("%.3g", Float64(x)); cf(x) = join([@sprintf("%.6f%+.6fi", real(z), imag(z)) for z in x], "  ")
for op in (5, 2)
    q = R11(B, op, 10, mk); p = q.p; O = p.O; c = p.c; v = B.(start(R11(Float64, op, 10, mk), MersenneTwister(1))); E = q.E; D = 12; TM = c.TM[1:D, 1:D]; JM = c.JM[1:D, 1:D]; cc = unit(v[8:10]); co(L) = L[1:D, :]; Rb = hcat(co(O.G3), co(O.Q3)*cc); S6 = hcat(co(O.JF), Rb)
    e10 = basis(zero(B), c.N, B)[1:D]; e10[D] = 0; e10 = unit(e10); top = zeros(B, D, 1); top[D] = 1; A2 = kern(Matrix{B}(I, D, D), hcat(e10, top, JM*S6), E); A0 = A2'*Rb; A1 = A2'*(TM*Rb)
    println("opening $op: singular values of A on R: ", join(f1.(svdvals(Float64.(A0))), " "), "; of As on R: ", join(f1.(svdvals(Float64.(A1))), " "))
    Z = collect(A0') \ collect(A1'); F = eigen(Float64.(Z)); println(" eigenvalues of z ", cf(complex.(F.values))); O5 = opdata(Float64, op); println(" zeros of g (p, w) ", cf([(O5[2]+s*sqrt(complex(O5[2]^2-4O5[3])))/2 for s in (1, -1)]))
    for k in 1:4; println("   eigenvector ", k, " as functional on R: ", join(f1.(real.(A0'*F.vectors[:, k])), " ")); end
    J = ForwardDiff.jacobian(z -> eqs(q, z), v); N = svd(Float64.(J[:, 11:14]); full=true); println(" singular values of the n2 block ", join(f1.(N.S), " ")); n = unit(v[11:14]); W = N.V[:, 3:4]; w = W*[-dot(Float64.(n), W[:, 2]), dot(Float64.(n), W[:, 1])]; w = w ./ norm(w); M = hcat(Float64.(n), w); println(" null direction w of n2; distance of the eigenvectors from <n2, w>: ", join([f1(norm(F.vectors[:, k] .- M*(M \ F.vectors[:, k]))) for k in 1:4], " "))
    println(" distance of z n2 from <n2, w>: ", f1((z = Float64.(Z*n); norm(z-M*(M \ z))/norm(z))))
    st(al) = (n2 = A2*al; n2b = A2*(Z*al); h = nullv(Rb, hcat(n2, n2b, TM'*n2b), E); Y = kern(Matrix{B}(I, D, D), hcat(e10, top, n2, n2b), E); (h, Y*Y')); s0 = st(n); s1 = st(unit(n .+ B(1e-6) .* B.(w))); println(" change per unit of w: h ", f1(min(norm(s1[1]-s0[1]), norm(s1[1]+s0[1]))*1e6), ", U(10) ", f1(norm(s1[2]-s0[2])*1e6)); flush(stdout)
end
