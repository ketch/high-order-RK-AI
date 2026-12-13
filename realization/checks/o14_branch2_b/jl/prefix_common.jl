# The opposite-prefix test (two univariate polynomials in the double node G), rebuilt from
# end_checks/README.md, "One univariate opposite-prefix test", and controls.
# S = (S_1..S_7): physical moments of the stage-eleven row of the end being tested.
#   H_j = S_{j+1} - G S_j (j = 1..6); P_G = signed cofactor vector of the 3x4 Hankel (H_{1+i+j});
#   D = 2 S(J^2(t^2 P_G)), E = S(J^2(t P_G)), U = 2 H(J(t^2 P_G)), V = H(J(t P_G));
#   P7 = D V - E U,  P12 = sum_i P_i D^i E^(3-i).
using Nemo

function prefix_polys(S::Vector)
    F = parent(S[1])
    FG, G = polynomial_ring(F, "G")
    H = [FG(S[j+1]) - G * FG(S[j]) for j in 1:6]
    Hk = matrix(FG, 3, 4, [H[1+i+j] for i in 0:2 for j in 0:3])
    Pc = [(-1)^jj * det(Hk[:, [c for c in 1:4 if c != jj + 1]]) for jj in 0:3]   # P_0..P_3
    @assert all(iszero, Hk * matrix(FG, 4, 1, Pc))
    iv(n) = inv(F(n))
    D = 2 * sum(Pc[jj+1] * S[jj+4] * iv((jj + 3) * (jj + 4)) for jj in 0:3)
    E = sum(Pc[jj+1] * S[jj+3] * iv((jj + 2) * (jj + 3)) for jj in 0:3)
    U = 2 * sum(Pc[jj+1] * H[jj+3] * iv(jj + 3) for jj in 0:3)
    V = sum(Pc[jj+1] * H[jj+2] * iv(jj + 2) for jj in 0:3)
    P7 = D * V - E * U
    P12 = sum(Pc[i+1] * D^i * E^(3 - i) for i in 0:3)
    return P7, P12, Pc, FG
end

Bmono(a, b) = factorial(big(a)) * factorial(big(b)) // factorial(big(a + b + 1))
# opposite stage-eleven row from the physical quintic f (coefficients of t^1..t^5):
#   S_j = B(J f, t'^j) = sum_i f_i/(i+1) B(t^(i+1), t^j)
function opposite_row(fphys::Vector)
    F = parent(fphys[1])
    toF(r) = F(ZZ(numerator(r))) * inv(F(ZZ(denominator(r))))
    [sum(fphys[i] * toF(Bmono(i + 1, j) // (i + 1)) for i in 1:5) for j in 1:7]
end
