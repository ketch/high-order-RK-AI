# build45.jl FILE LINE OUT BITS [lin] [k3 k4] : tableau with 45 stages from z (53) | o (5) | ex (tmp/t45.jl); with "lin": from a line of tmp/l45.jl (h | w | y | a | o | ex) without the tree equations
include("joint45.jl"); include("join21.jl"); include("lefttab.jl")
f6(x) = Float64.(x)
function newtonB(F, g, z, rk; lin=false)
    tol = B(2)^(-precision(B)*0.75)
    for it in 1:60
        r1 = F(z); r2 = lin ? B[] : g(z); @printf("newton %d %.2e %.2e\n",it,Float64(norm(r1)),lin ? 0. : Float64(norm(r2))); flush(stdout); (norm(r1)<tol && (lin || norm(r2)<tol)) && return z; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(F,z); S = svd(f6(J);full=true); it==1 && println("   singular values ",round.(S.S[rk-2:rk+1],sigdigits=3)); U = B.(S.U[:,1:rk]); V = B.(S.V[:,1:rk]); K = U'*J*V; a = -V*lsqv(K,U'*r1); if lin; z += a; continue; end
        N = B.(S.V[:,rk+1:end]); N -= V*lsq(K,U'*J*N); J2 = ForwardDiff.jacobian(g,z); D = J2*N; sc = [1/sqrt(sum(abs2,D[i,:])) for i in axes(D,1)]; D = sc.*D; S2 = svd(f6(D)); it==1 && println("   tree equations ",round.(S2.S,sigdigits=3)); V4 = B.(S2.V); z += a-N*(V4*lsqv(D*V4,sc.*(r2+J2*a)))
    end
end
function main()
    lin = "lin" in ARGS; A0 = filter(!=("lin"),ARGS); setprecision(B,parse(Int,A0[4])); v = parse.(B,split(readlines(A0[1])[parse(Int,A0[2])])); z,o,ex = lin ? from45(v) : (v[1:53],Int.(v[54:58]),Int(v[59])); k3,k4 = length(A0)>5 ? parse.(B,A0[5:6]) : (B(1)/10,B(3)/20); n = 45
    z = newtonB(z->F45(z,o,ex),z->g45t(z,o),z,RK45;lin=lin); L = leftpart(h18(z[1:17]);k3=k3,k4=k4); Z = rightO(z[18:36],z[11:14],z[37:41],z[42:51],o;k34=(z[52],z[53])); A,b,cc,info = join21(L,Z,2:14); println(info); println("nodes ",round.(f6(cc),digits=4)); println("diagonal ",round.(f6(diag(A)),digits=4)); println("b ",round.(f6(b),sigdigits=3))
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(A0[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(A0[3],"w") do io; println(io,"# DIRK, 45 stages, order 21",lin ? " for linear problems only" : "","; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=14 ? "0" : fs(b[i])); end; end
    open(A0[3]*".par","w") do io; println(io,join([[fs(x) for x in [z;k3;k4]];string.(o);string(ex)]," ")); end
end
main()
