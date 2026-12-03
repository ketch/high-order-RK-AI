using Pkg
Pkg.activate(ARGS[1])
Pkg.add(["JuMP","Ipopt","ForwardDiff","LeastSquaresOptim"])
Pkg.precompile()
Pkg.status()
