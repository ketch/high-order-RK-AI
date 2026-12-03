# Does J_z = transpose(JT) * D cost the same as J * D (BLAS gemm, one thread)?
using LinearAlgebra; BLAS.set_num_threads(1)
for (N, n, nz) in ((3047, 210, 84), (7813, 300, 96))
    J = randn(N, n); JT = permutedims(J); D = randn(n, nz); Jo = zeros(N, nz)
    tm(f) = (f(); f(); t = time_ns(); c = 0; while time_ns() - t < 2e9; f(); c += 1; end; (time_ns() - t) / c / 1e6)
    a = tm(() -> mul!(Jo, J, D)); b = tm(() -> mul!(Jo, transpose(JT), D))
    mul!(Jo, J, D); X = copy(Jo); mul!(Jo, transpose(JT), D)
    println("N=$N n=$n nz=$nz: J*D $(round(a, digits=2)) ms, transpose(JT)*D $(round(b, digits=2)) ms, max diff $(maximum(abs, X .- Jo))")
end
