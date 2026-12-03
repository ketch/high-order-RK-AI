include("rkeval.jl")
for (s,p) in [(7,6),(11,8),(16,10)]
    T = loadtab(s,p); X = loadstarts(s,p)
    r = residual(T, X[:,1]); r0 = parse.(Float64, readlines("res0_s$(s)_p$(p).txt"))
    println((s,p), " maxrelerr ", maximum(abs.(r .- r0) ./ (1 .+ abs.(r0))))
end
