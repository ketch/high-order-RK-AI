# Faster copyto! for the copy that NonlinearSolve's DampedNewtonDescent (least_squares mode) does at every
# LM step, `copyto!(@view(cache.J[1:m, :]), J)` (NonlinearSolveBase descent/damped_newton.jl): Base copies
# this SubArray element by element with Cartesian indexing (about 5% of a lob19 solve in the profile).
# This method copies column by column with memmove. It is type piracy (a Base method for Base types), so
# it is switched by FASTCOPY[] (off by default) and falls back to Base's method when off or when the
# arrays might alias. Same result either way (plain copy).
const FASTCOPY = Ref(false)
const RowBlock = SubArray{Float64, 2, Matrix{Float64}, Tuple{UnitRange{Int}, Base.Slice{Base.OneTo{Int}}}, false}
function Base.copyto!(dest::RowBlock, src::Matrix{Float64})
    if !FASTCOPY[] || Base.mightalias(dest, src) || size(dest) != size(src)
        return invoke(copyto!, Tuple{AbstractArray, AbstractArray}, dest, src)
    end
    P = parent(dest); r = dest.indices[1]; m = length(r); ld = size(P, 1); o = first(r) - 1
    @inbounds for j in 1:size(src, 2)
        copyto!(P, (j - 1) * ld + o + 1, src, (j - 1) * m + 1, m)
    end
    return dest
end
