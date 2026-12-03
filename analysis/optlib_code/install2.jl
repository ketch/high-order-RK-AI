using Pkg
Pkg.activate(ARGS[1])
Pkg.add(["NonlinearSolve","ForwardDiff","JSON","LinearAlgebra"])
Pkg.precompile()
Pkg.status()
