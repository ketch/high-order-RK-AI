# rank32.jl FILE.par : rank of all equations (fl, (T), left end; 40 numbers) at a solution, 32 unknowns, with 520 bits (pivoted QR)
include("newtS.jl"); include("assembleS.jl"); include("leftT.jl")
setprecision(B,520); u = parse.(B,split(read(ARGS[1],String))); k3,k4 = u[33:34]; u = u[1:32]; P = B.(precond(live(Float64.(u[1:23]))))
ins(y) = [gp(y[1:6];k3=zero(y[1])+k3,k4=zero(y[1])+k4);y[7];zero(y[1]);y[8:9]]
f(u) = [fl(u[1:23]);P*raw4(u[1:23]);zres(ins(u[24:32]),zdata(u[1:6]))]
println("residual ",Float64(norm(f(u)))); J = ForwardDiff.jacobian(f,u)
for (n,r) in (("linear part",[1:size(J,1)-18;size(J,1)-13:size(J,1)]),("all",1:size(J,1))); d = sort(abs.(diag(qr(J[r,:],ColumnNorm()).R)),rev=true); println(n,": ",length(r)," equations, diagonal of R, entries 26..32: ",Float64.(round.(d[26:32],sigdigits=3))); end
