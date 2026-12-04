# Least-squares linear solver for NonlinearSolve's Levenberg-Marquardt (least_squares mode) that reuses
# one QR factorization of the Jacobian across damping values (performance agent, 2026-12-04).
#
# In least_squares mode, NonlinearSolve's DampedNewtonDescent solves, at every step (twice with geodesic
# acceleration), min_u || A u - b || with A = [J; S] ((m + n) x n, S = sqrt(D) the damping block, which
# changes with the damping lambda at every step) and b = [b1; b2]. The default solver does a new
# unpivoted Householder QR of the whole (m + n) x n matrix A each time. Here J = Q1 R is factored once per
# new Jacobian (detected through a counter that j! increments), and each solve reduces to
#     min || [R; S] u - [Q1' b1; b2] ||,
# a (2n) x n problem (the component of b1 orthogonal to range(Q1) does not change the minimizer). This
# is the same least-squares solution in exact arithmetic (MINPACK's lmpar uses the same reduction), so
# the iteration map is unchanged; only rounding differs.
using LinearAlgebra, NonlinearSolve
# LinearSolve and SciMLBase are dependencies of NonlinearSolve but not direct dependencies of the shared
# environment (~/rk_julia/jlenv_ns), so take the already loaded modules instead of `using` them.
isdefined(@__MODULE__, :LinearSolve) || (const LinearSolve = only(m for (id, m) in Base.loaded_modules if id.name == "LinearSolve"))
isdefined(@__MODULE__, :SciMLBase) || (const SciMLBase = only(m for (id, m) in Base.loaded_modules if id.name == "SciMLBase"))

mutable struct CQRState
    jver::Base.RefValue{Int}          # incremented by j! at every new Jacobian
    ver::Int                          # jver at the last factorization (-1: none)
    Jw::Matrix{Float64}               # m x n work copy (overwritten by the QR)
    F::Any                            # QRCompactWY of Jw
    c::Vector{Float64}                # m: Q' b1
    RS::Matrix{Float64}               # 2n x n: [R; S]
    rhs::Vector{Float64}              # 2n
    check::Bool                       # if true, assert that A[1:m, :] equals the factored J (debug)
    Jref::Matrix{Float64}
    nfact::Int; nsolve::Int
end
CQRState(jver, m, n; check = false) = CQRState(jver, -1, zeros(m, n), nothing, zeros(m), zeros(2n, n),
                                               zeros(2n), check, check ? zeros(m, n) : zeros(0, 0), 0, 0)

struct CachedQRLS <: LinearSolve.SciMLLinearSolveAlgorithm
    st::CQRState
end
LinearSolve.needs_concrete_A(::CachedQRLS) = true
LinearSolve.needs_square_A(::CachedQRLS) = false
LinearSolve.default_alias_A(::CachedQRLS, A, b) = false
LinearSolve.default_alias_b(::CachedQRLS, A, b) = false

function SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::CachedQRLS; kwargs...)
    st = alg.st
    A = cache.A; b = cache.b; u = cache.u
    m, n = size(st.Jw)
    size(A) == (m + n, n) || error("CachedQRLS: A is $(size(A)), expected $((m + n, n)) ([J; sqrt(D)])")
    if st.ver != st.jver[]
        for j in 1:n                                   # column by column (contiguous; the view copy is slow)
            copyto!(st.Jw, (j - 1) * m + 1, A, (j - 1) * (m + n) + 1, m)
        end
        st.F = qr!(st.Jw)
        st.ver = st.jver[]; st.nfact += 1
        st.check && copyto!(st.Jref, view(A, 1:m, :))
    elseif st.check
        view(A, 1:m, :) == st.Jref || error("CachedQRLS: J block changed without a new Jacobian")
    end
    st.nsolve += 1
    F = st.F
    copyto!(st.c, 1, b, 1, m)
    lmul!(F.Q', st.c)                                  # c[1:n] = Q1' b1
    RS = st.RS; fill!(RS, 0.0)
    R = F.R                                            # view-free: F.R allocates an n x n triangle
    @inbounds for j in 1:n, i in 1:j
        RS[i, j] = R[i, j]
    end
    @views RS[n+1:2n, :] .= A[m+1:m+n, :]
    @views st.rhs[1:n] .= st.c[1:n]
    @views st.rhs[n+1:2n] .= b[m+1:m+n]
    G = qr!(RS)
    ldiv!(G, st.rhs)                                   # least squares: solution in rhs[1:n]
    @views u .= st.rhs[1:n]
    cache.isfresh = false
    return SciMLBase.build_linear_solution(alg, u, nothing, cache; retcode = SciMLBase.ReturnCode.Success)
end

"""Wrap j! so that it increments the Jacobian counter used by CachedQRLS."""
function counted_jac(j!, jver::Base.RefValue{Int})
    return (J, z, p = nothing) -> (j!(J, z, p); jver[] += 1; J)
end
