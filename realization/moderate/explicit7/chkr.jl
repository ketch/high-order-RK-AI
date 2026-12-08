# julia chkr.jl K marksfile: conditions behind the triples of red12.jl in 300 bits: rank of A on R, zn = n(s.), dimensions; number of visible parameters of the free stages (rank of the derivative of the space U(11) before 28')
include("red12.jl")
setprecision(300); const B = BigFloat; K = parse(Int, ARGS[1]); mk = parse.(Float64, split(first(l for l in eachline(ARGS[2]) if startswith(l, "$K ")))[2:end]); f1(x) = @sprintf("%.1e", Float64(x)); sv(M) = join(f1.(svdvals(Float64.(M))), " ")
for op in (5, 2)
    q = R12(B, op, K, mk); c = q.p.c; v = B.(start(R12(Float64, op, K, mk), MersenneTwister(3))); D = eqs(q, v; detail=true); DD = 13; TM = c.TM[1:DD, 1:DD]; JM = c.JM[1:DD, 1:DD]; Id = Matrix{B}(I, DD, DD); e0 = basis(zero(B), c.N, B)[1:DD]; lo(j) = (f = copy(e0); f[j+2:DD] .= 0; hcat(unit(f), Id[:, j+2:DD])); println("opening $op")
    for (nm, S, F, j, n, nz) in (("triple 2", D.S6, q.p.O.F2[1:DD, :], 10, D.n2, D.n2b), ("triple 3", D.S7, D.F, 11, D.n3, D.n3b), ("triple 4", D.S7b, D.Fb, 12, D.N, D.Nz))
        A = kern(Id, hcat(lo(j), JM*S), q.E); Q = gs(S'*(JM*F)); R = S*compl(Q, randn(size(S, 2), size(S, 2)-2)); P = S*S'; println(" $nm: dim A $(size(A, 2)), A on R: ", sv(A'*R), "; As on R: ", sv(A'*(TM*R)), "; zn = n(s.) on S: ", f1(norm(S'*(TM'*n .- nz))/norm(n)), "; n, zn kill JS: ", f1(norm((JM*S)'*hcat(n, nz))/norm(n)), "; JF, sF, F in S: ", f1(norm(JM*F-P*JM*F)), " ", f1(norm(TM*F-P*TM*F)), " ", f1(norm(F-P*F)))
    end
    g(z) = (H = eqs(q, z; detail=true); vec(vcat(H.S7b*H.S7b', H.Fb*H.Fb'))); J = ForwardDiff.jacobian(g, v); i = 1+q.p.I; J = J[:, [i+1:i+14; i+15:i+17]]; println(" parameters of the free stages: ", size(J, 2), " unknowns (5 scalings), singular values ", sv(J)); g2(z) = (H = eqs(q, z; detail=true); vec(vcat(H.S7*H.S7', H.F*H.F'))); J = ForwardDiff.jacobian(g2, v)[:, [i+1:i+9; i+15]]; println(" the same after 22': ", size(J, 2), " unknowns (3 scalings), singular values ", sv(J)); flush(stdout)
end
