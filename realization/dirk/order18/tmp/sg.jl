# sg.jl FILES.. : for linear zeros: signs of the weights, eigenvalues of the 4 x 4 form G (raw4 = G t), sum b t^2 relative
include("../newtS.jl"); using Printf; BLAS.set_num_threads(1)
for f in ARGS, (i,l) in enumerate(eachline(f))
    z = parse.(Float64,split(l)); Q = trycatch(()->live(z)); Q===nothing && continue; G = diagm(Q.b1[2:5])+Q.rho[:,2:5]'*((1 ./Q.eta).*Q.rho[:,2:5]); s = abs.(diag(G)).^.5; e = eigvals(Symmetric(G./(s*s'))); b = [Q.b1;reverse(Q.eta)]; t = [Q.t;reverse(Q.tr./Q.eta)]; w = b.*t.^2
    @printf("%s %d neg %d sum bt2 rel %.2g eig %s  |b| %.0e %.0e log|b| %s\n",f[end-8:end],i,count(<(0),b),sum(w)/sum(abs,w),string(round.(e,sigdigits=2)),minimum(abs,b),maximum(abs,b),join([b[k]<0 ? "-" : "+" for k in eachindex(b)]))
end
