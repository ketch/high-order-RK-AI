# Newton's method in high precision and the tableau.  usage: build.jl ZEROFILE LINE OUT MODE BITS [k3 k4 of the left half]
# MODE lin: only the linear system (14 equations); nl: also (E) and (H) (20 equations)
include("core.jl"); using .C15, LinearAlgebra, ForwardDiff, Printf
const TP = BigFloat
g0(z) = (Q = C15.all_(z).Q; [Q.E/Q.scE; Q.H/Q.sH])
"rows r_s and matrix A of a half with n stages, from the functionals"
function half_tableau(nu, x, k, n)
    S = TP; T, Jm = C15.tab(S)[1:2]; r = zeros(S,n,n); A = zeros(S,n,n); r[1,1] = 1; t1 = C15.evp(one(S),1)[1]; err = zero(S)
    for s in 2:n
        j = C15.ORD[s]; av = [i for i in 2:s-1 if C15.ORD[i] >= j-1]; v = nu[s]
        comb(c1, rhs) = (w = zeros(S,n); w[1] = c1; if !isempty(av); M = C15.hc([nu[i][1:j-1] for i in av]); c = C15.lsq(M, reshape(rhs,:,1)); err = max(err, norm(M*c-rhs)/norm(v)); for (a,i) in enumerate(av); w += c[a]*r[i,:]; end; end; w)
        mp = comb(-v[1]/t1, -(T[1:j,1:j-1]'*v[1:j]-x[s]*v[1:j-1])); g = comb(v[1]/t1, Jm[1:j,1:j-1]'*v[1:j]-k[s]*v[1:j-1])
        m = zeros(S,n); for l in 1:s-1; m[l] = mp[l]/(x[l]-x[s]); end
        z = sum(m); A[s,:] = (g+A'*m-k[s]*m)/z; A[s,s] = k[s]; r[s,:] = -m; r[s,s] = z
    end
    r, A, err
end
function opening(xi, th, k3, k4)
    S = TP; T, Jm, _, _, Mo = C15.tab(S); a = S[1]; for j in 1:4; push!(a, xi*a[j]/(j+1-th)); end
    n5 = Mo[1:5,1:5]'*[a[j]*factorial(j) for j in 1:5]; n4 = Jm[1:5,1:4]'*n5; n3 = Jm[1:4,1:3]'*n4-k4*n4[1:3]; n2 = Jm[1:3,1:2]'*n3-k3*n3[1:2]
    s = C15.lsq([n3[1:2] n2[1:2]], reshape(T[1:3,1:2]'*n3[1:3],:,1)); k2 = (Jm[1:2,1]'*n2[1:2])/n2[1]
    [S[],n2,n3,n4], [S(0),2k2,s[1],xi+(th-1)*k4], [S(0),k2,k3,k4]
end
function main()
    setprecision(BigFloat, parse(Int,ARGS[5])); nl = ARGS[4]=="nl"; z = parse.(TP, split(readlines(ARGS[1])[parse(Int,ARGS[2])])); length(z)==20 && (z = [z; big"0.13"; big"0.21"])
    f(z) = nl ? [C15.linres(z); g0(z)] : C15.linres(z); rk = nl ? 20 : 14; eps_ = TP(2)^(-precision(TP)*0.8)
    for it in 1:40
        r = f(z); n = norm(r); @printf("newton %d  %.2e\n", it, Float64(n)); n < eps_ && break; it == 40 && error("no convergence")
        J = ForwardDiff.jacobian(f, z); F = svd(Float64.(J)); it == 1 && println("singular values ", round.(F.S, sigdigits=3)); U = TP.(F.U[:,1:rk]); V = TP.(F.V[:,1:rk]); z -= V*vec(C15.lsq(U'*J*V, reshape(U'*r,:,1)))
    end
    A = C15.all_(z); Q = A.Q; @printf("join: B(u,v) %.3e  middle node %.6f\n", Float64(A.g), Float64(A.xm)); println("(E)/scale ", Float64.(Q.E/Q.scE), "  (H)/scale ", Float64(Q.H/Q.sH))
    k3, k4 = length(ARGS)>6 ? parse.(TP, ARGS[6:7]) : (big"0.1", big"0.15")
    n0, x0, kk0 = opening(z[1], TP(0), k3, k4); L, R = A.L, A.R; nuL = [n0; L.nu[5:11]]; xL = [x0; L.x[5:11]]; kL = [kk0; L.k[5:11]]
    rL, A1, e1 = half_tableau(nuL, xL, kL, 11); rR, A2, e2 = half_tableau(Q.nuR, Q.xR, [R.k; TP(0)], 12)
    @printf("consistency of the rows %.1e %.1e, rows left/right against core.jl %.1e %.1e\n", Float64(e1), Float64(e2), Float64(norm(rL[9:11,:]-Q.rL[9:11,:])), Float64(norm(rR-Q.rR)))
    # join
    T, Jm, I0, I1, _ = C15.tab(TP); nz = C15.WL[2:7]; Lg = C15.inv_(Matrix(C15.hc([C15.evp(xL[j],6) for j in nz])')); sg = [isodd(k) ? 1 : -1 for k in 1:8]
    f7 = [Q.f; zeros(TP,1,12)]; A21 = zeros(TP,12,11); phi1 = C15.lsq(Matrix(C15.hc([C15.evp(TP(i)/7,1) for i in 1:1])'), reshape([TP(1)/7],1,1))[1]       # t = phi1 * phi_1
    for i in 1:12
        W = Jm[1:7,1:6]*Q.f[:,i]; i == 1 && (W[1] += phi1); c0 = -A2[1,i]; for k in 1:12; W -= A2[k,i]*f7[:,k]; end                                   # constant part c0
        la = zeros(TP,11); w6 = sg[1:6].*W[1:6]+c0*I0[1:6]; for (a,j) in enumerate(nz); la[j] = dot(w6, Lg[:,a]); end
        la[1] = dot(W, I0[1:7])+c0-sum(la)
        A21[i,:] = sum(A2[k,i]*Q.rho[k,:] for k in 1:12)+la-A1'*Q.rho[i,:]
    end
    M = zeros(TP,23,23); b = zeros(TP,23); M[1:11,1:11] = A1; b[1:11] = Q.b1; pos(i) = 24-i; eta = Q.eta
    for i in 1:12; b[pos(i)] = eta[i]; M[pos(i),1:11] = A21[i,:]/eta[i]; for k in 1:12; M[pos(i),pos(k)] = A2[k,i]*eta[k]/eta[i]; end; end
    c = [xL; reverse(Q.y)]; @printf("row sums %.1e  above diagonal %.1e  max|a| %.4g max|b| %.4g min|b| on W %.1e\n", Float64(maximum(abs.(sum(M,dims=2)-c))), Float64(maximum(abs(M[i,j]) for i in 1:23 for j in i+1:23)), Float64(maximum(abs,M)), Float64(maximum(abs,b)), Float64(minimum(abs(b[i]) for i in [1,5,7:23...])))
    println("nodes ", round.(Float64.(c),digits=5)); println("diagonal ", round.(Float64.(diag(M)),digits=5)); println("b ", round.(Float64.(b),sigdigits=4)); println("t ", round.(Float64.([Q.t; reverse(Q.tc)]),sigdigits=4))
    dg = floor(Int, precision(TP)*0.30103*0.72); fs(x) = string(round(x, sigdigits=dg)); isfile(ARGS[3]) && error("output file exists")
    open(ARGS[3],"w") do io
        println(io, "# DIRK, 23 stages, mode $(ARGS[4]); lines: a i j value, b i value; c = A1"); for i in 1:23, j in 1:i; println(io, "a $i $j ", fs(M[i,j])); end; for i in 1:23; println(io, "b $i ", fs(b[i])); end
    end
    open(ARGS[3]*".par","w") do io; println(io, Base.join(fs.(z)," ")); end
end
main()
