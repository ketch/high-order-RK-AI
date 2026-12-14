# Positive control linking our equations to the curve C of round 8: the transverse points (verified on our own
# equations in transverse.jl) lie on C. Also fixes the layout of C.txt.
include("base.jl")
include("modalg.jl")
include("loadC.jl")
const centres = read_centres(ARGS[1])
v = readC(ARGS[2])
cmapA(G) = x -> G.A(Fp(mod(BigInt(x), PR)))
for layout in (:kmajor, :Xmajor)
    Cm = Cmat(v, layout)
    for tag in ("ed", "ns", "ti")
        arr = centres[tag]
        G = Alg(polyFromAsc(arr[1]))
        kk_ = el(G, polyFromAsc(arr[2])); XX_ = el(G, polyFromAsc(arr[3]))
        val = evalC(Cm, kk_, XX_, cmapA(G))
        println("layout $layout group $tag: C(k,X) = 0 on the support: ", iszeroA(G, val))
        flush(stdout)
    end
end
