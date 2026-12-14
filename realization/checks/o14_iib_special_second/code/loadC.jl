# Load the plane curve C(k, X) of round 8 (data file C.txt: 421 x 325 integer coefficients, one per line) and
# determine the layout by evaluating at points of the transverse groups (which we verified on our own equations).
using Nemo

function readC(path)
    v = Vector{ZZRingElem}(undef, 421 * 325)
    i = 0
    for l in eachline(path)
        i += 1
        v[i] = ZZ(parse(BigInt, l))
    end
    @assert i == 421 * 325
    v
end
# layout :kmajor: line = i*325 + j + 1 (coefficient of k^i X^j);  :Xmajor: line = j*421 + i + 1
Cmat(v, layout) = layout == :kmajor ? [v[i*325+j+1] for i in 0:420, j in 0:324] : [v[j*421+i+1] for i in 0:420, j in 0:324]

# evaluate C at (k, X) in any ring R (coefficients mapped by cmap)
function evalC(Cm, kv, Xv, cmap)
    o = one(kv)
    acc = zero(kv)
    for i in 420:-1:0
        row = zero(kv)
        for j in 324:-1:0
            row = row * Xv + cmap(Cm[i+1, j+1])
        end
        acc = acc * kv + row
    end
    acc
end
