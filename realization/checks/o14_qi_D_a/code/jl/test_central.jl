include("central.jl")
E = load_forms(ARGS[1])
L, N = ninth_arrays(20261213)
@time D = build_D(E, L, N)
println("max w-degree ", maximum(degree(D[a, b], 1) for a in 1:126, b in 1:126),
        " max s-degree ", maximum(degree(D[a, b], 2) for a in 1:126, b in 1:126))
println("rows independent of s: ", count(a -> all(degree(D[a, b], 2) <= 0 for b in 1:126), 1:126))
# control: constant section f = x^1, g = (1,-14,56,-84,42) kills the eight central forms for all w
g = [1, -14, 56, -84, 42]
for r in 1:8
    v = sum(E[r, 1, j] * g[j] for j in 1:5)
    println("form ", r, " at (x, g_1): ", v)
end
