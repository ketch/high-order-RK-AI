# Independent whole-lemma check of lem:T4 and lem:T5 (proof.tex Sec. 5.6) at the level of the
# blueprint's TailData interface (p2b blueprint Sec. 4.1), by Groebner bases over Q (Groebner.jl,
# randomized multi-modular F4; each unit-ideal result is recomputed with a second random seed).
# NOTE: Groebner.jl's certify=true only checks that the input reduces to 0 modulo the output and that the
# output is a Groebner basis; it does not show that 1 lies in the input ideal. So a unit-ideal result
# here is probabilistic (it is wrong only if every prime used is bad), not a certificate.
#
# Model (m = 4 for T4, m = 5 for T5; J = m-1 = p-2-k' at the extreme k'):
#   tail stages 0..m-1 (= e..e+m-1 in Lean); unknowns c_i (nodes; free because columns < e are free),
#   a_ij (0<=j<i<m), v_i, b_i, d_i, and n (a symbol, or a fixed integer).
#   hb:  H_j := b^T A^j v                       (j <= J)
#   hC:  b^T A^j C A^i v = H_{i+j} - (n+j+1) H_{i+j+1}   (i+j+1 <= J)
#   hd:  d^T w v = 0 for every word w with |w| + 1 <= J
#   nonvanishing: d_{m-1} != 0, b_{m-1} != 0, c_{m-1} != 1   (+ branch hypotheses)
# By homogeneity in b and in d we may set b_{m-1} = d_{m-1} = 1. Optional (flag "norm"): when the
# branch has all subdiagonal a_{i+1,i} and v_0 nonzero (H_{m-1} != 0), a diagonal similarity
# (v -> Dv, A -> DAD^{-1}, b,d -> D^{-1}b, D^{-1}d; C commutes with D; every pairing b^T w v,
# d^T w v is invariant) sets a_{i+1,i} = 1 and v_0 = 1.
#
# For each conclusion g = 0 we test that  hyps + (nonzero conditions via z*f = 1) + g*z0 = 1
# generates the unit ideal. For a nonvanishing conclusion f != 0 we test hyps + f = 0 -> unit ideal.
#
# Usage: julia check_p2b_tails_gb.jl <case> <n|sym> [norm]
#   cases: T4a T4b T4c T4d T4e T5a T5b T5c

using Groebner, AbstractAlgebra

const CASE = ARGS[1]
const NARG = ARGS[2]
const NORM = length(ARGS) >= 3 && ARGS[3] == "norm"
const m = CASE[1:2] == "T4" ? 4 : 5
const J = m - 1

names = String[]
for i in 0:m-1; push!(names, "c$i"); end
for i in 0:m-1, j in 0:i-1; push!(names, "a$(i)$(j)"); end
for i in 0:m-1; push!(names, "v$i"); end
for i in 0:m-2; push!(names, "b$i"); end
for i in 0:m-2; push!(names, "d$i"); end
NARG == "sym" && push!(names, "n")
nz = 6   # Rabinowitsch variables
for k in 1:nz; push!(names, "z$k"); end

R, X = polynomial_ring(QQ, names; internal_ordering=:degrevlex)
V = Dict(zip(names, X))
c = [V["c$i"] for i in 0:m-1]
A = [ (j < i) ? V["a$(i-1)$(j-1)"] : zero(R) for i in 1:m, j in 1:m ]
v = [V["v$i"] for i in 0:m-1]
b = vcat([V["b$i"] for i in 0:m-2], [one(R)])
d = vcat([V["d$i"] for i in 0:m-2], [one(R)])
n = NARG == "sym" ? V["n"] : R(parse(Int, NARG))
z = [V["z$k"] for k in 1:nz]

if NORM
    # subdiagonal = 1, v0 = 1 (valid only in branches with H_{m-1} != 0)
    for i in 1:m-1
        A[i+1, i] = one(R)
    end
    v[1] = one(R)
end

mulA(x) = A * x
mulC(x) = [c[i] * x[i] for i in 1:m]
dotv(x, y) = sum(x[i] * y[i] for i in 1:m)
Apow(x, k) = (for _ in 1:k; x = mulA(x); end; x)

function words(L)
    W = [Symbol[]]
    for l in 1:L
        for w in filter(w -> length(w) == l - 1, W)
            push!(W, vcat([:A], w)); push!(W, vcat([:C], w))
        end
    end
    W
end
function act(w, x)
    for Z in reverse(w)
        x = Z == :A ? mulA(x) : mulC(x)
    end
    x
end

H = [dotv(b, Apow(v, j)) for j in 0:J]          # H[j+1] = H_j
Hf(j) = H[j+1]
hyps = typeof(one(R))[]
for i in 0:J, j in 0:J
    if i + j + 1 <= J
        push!(hyps, dotv(b, Apow(mulC(Apow(v, i)), j)) - (Hf(i + j) - (n + j + 1) * Hf(i + j + 1)))
    end
end
for w in words(J - 1)
    push!(hyps, dotv(d, act(w, v)))
end
filter!(!iszero, hyps)

# nonvanishing hypotheses common to all branches: c_{m-1} != 1 (b, d normalized to 1)
base_nz = [c[m] - 1]
if NARG == "sym"
    # n is a natural number in Lean; we do not assume anything about n here (no inverse of n+k)
end

a_last = A[m, m-1]
# branch hypotheses (equalities, nonzeros) and conclusions (list of (kind, poly))
eqs = typeof(one(R))[]; nzs = copy(base_nz); concl = Tuple{Symbol,typeof(one(R))}[]
if CASE == "T4a"
    push!(nzs, Hf(3))
    push!(concl, (:nonzero, A[4,3] * A[3,2] * A[2,1] * v[1]))
    Dn = A[2,1] * v[1]                          # (Av)_1, nonzero in this branch
    thn = (c[2] - c[1]) * v[2]                  # theta * Dn  (stage 1 of Cv = c0 v + theta Av)
    Av = mulA(v)
    for i in 1:m
        push!(concl, (:zero, Dn * (c[i] * v[i] - c[1] * v[i]) - thn * Av[i]))
    end
    for j in 0:2
        push!(concl, (:zero, Dn * (1 - c[1]) * Hf(j) - (thn + (n + j + 1) * Dn) * Hf(j + 1)))
    end
elseif CASE == "T4b"
    push!(nzs, Hf(2)); push!(nzs, Hf(3))
    push!(concl, (:zero, c[1] - c[2]))
    for i in 1:m; push!(concl, (:zero, c[i] * v[i] - c[1] * v[i])); end
    for j in 0:2; push!(concl, (:zero, (1 - c[1]) * Hf(j) - (n + j + 1) * Hf(j + 1))); end
elseif CASE == "T4c"
    push!(nzs, Hf(3)); push!(eqs, Hf(2))
    push!(concl, (:zero, Hf(1)))
elseif CASE == "T4d"
    push!(eqs, Hf(3)); push!(nzs, a_last)
    push!(concl, (:zero, Hf(2)))
elseif CASE == "T4e"
    push!(eqs, Hf(3)); push!(eqs, a_last); push!(nzs, Hf(2))
    push!(concl, (:zero, c[1] - 1)); push!(concl, (:zero, c[2] - 1))
elseif CASE == "T4x"        # strengthened (d): H3 = 0 -> H2 = 0, no condition on a_{s,s-1}
    push!(eqs, Hf(3))
    push!(concl, (:zero, Hf(2)))
elseif CASE == "T4evac"     # are the hypotheses of (e) contradictory?  conclusion "1 = 0"
    push!(eqs, Hf(3)); push!(eqs, a_last); push!(nzs, Hf(2))
    push!(concl, (:zero, one(R)))
elseif CASE == "T5x"        # strengthened (b): H4 = 0 -> H3 = 0
    push!(eqs, Hf(4))
    push!(concl, (:zero, Hf(3)))
elseif CASE == "T5cvac"
    push!(eqs, Hf(4)); push!(eqs, a_last); push!(nzs, Hf(3))
    push!(concl, (:zero, one(R)))
elseif CASE == "T5a"
    push!(nzs, Hf(4))
    for j in 1:3; push!(concl, (:zero, Hf(j))); end
elseif CASE == "T5b"
    push!(eqs, Hf(4)); push!(nzs, a_last)
    push!(concl, (:zero, Hf(3)))
elseif CASE == "T5c"
    push!(eqs, Hf(4)); push!(eqs, a_last); push!(nzs, Hf(3))
    for i in 1:3; push!(concl, (:zero, c[i] - 1)); end
else
    error("unknown case")
end
# mutants: statements NOT claimed by the lemma, expected NOT to follow (tests that the method can fail)
mut = Dict("T4a" => (c[2] - c[3]) * v[2], "T4b" => c[2] - c[3], "T4c" => Hf(0), "T4d" => (haskey(ENV, "MUTH") ? Hf(parse(Int, ENV["MUTH"])) : Hf(0)),
           "T4e" => c[3] - 1, "T5a" => Hf(0), "T5b" => Hf(2), "T5c" => c[4] - 1, "T4x" => Hf(0), "T4evac" => Hf(0), "T5x" => Hf(0), "T5cvac" => Hf(0))
push!(concl, (:mutant, mut[CASE]))
if NARG == "sym" && get(ENV, "NPOS", "0") == "1"
    # n is a natural number in Lean: add (n+1)...(n+5) != 0
    push!(nzs, (n + 1) * (n + 2) * (n + 3) * (n + 4) * (n + 5))
end
@assert length(nzs) + 1 <= nz

println("case=$CASE n=$NARG npos=$(get(ENV, "NPOS", "0")) norm=$NORM  vars=$(length(names)) hyps=$(length(hyps)) eqs=$(length(eqs)) nonzeros=$(length(nzs))")
flush(stdout)
nzpolys = [z[k] * nzs[k] - 1 for k in 1:length(nzs)]
allok = true
# non-vacuity: the hypotheses of the branch must be consistent. Non-unit results (consistency, mutants)
# are computed modulo the prime 2^31 - 1 only (a unit ideal over Q stays unit modulo all but finitely
# many primes; witnesses over R come from check_p2b_tails_newton.py).
const Fp = AbstractAlgebra.GF(2147483647)
Rp, _ = polynomial_ring(Fp, names; internal_ordering=:degrevlex)
modp(f) = map_coefficients(q -> Fp(numerator(q)) * inv(Fp(denominator(q))), f; parent=Rp)
for (kind, g) in concl
    if iszero(g)
        println("  conclusion trivially true (g = 0 identically)"); continue
    end
    F = vcat(hyps, eqs, nzpolys, kind == :nonzero ? [g] : [z[length(nzs)+1] * g - 1])
    t0 = time()
    if kind == :mutant
        if get(ENV, "SKIPNU", "0") == "1"; continue; end
        Gm = groebner(modp.(F))
        unitm = (length(Gm) == 1 && isone(Gm[1]))
        global allok &= !unitm
        println("  mutant (not claimed) conclusion: unit ideal mod p = $unitm (expected false)   ($(round(time()-t0, digits=1)) s)")
        flush(stdout)
        continue
    end
    G = groebner(F; seed=42)
    unit = (length(G) == 1 && isone(G[1]))
    if unit   # repeat with an independent random choice of primes
        G2 = groebner(F; seed=4242)
        unit = (length(G2) == 1 && isone(G2[1]))
    end
    global allok &= (kind == :mutant ? !unit : unit)
    println("  $(kind) conclusion: unit ideal = $unit   ($(round(time()-t0, digits=1)) s, |G| = $(length(G)))")
    flush(stdout)
end
if get(ENV, "SKIPNU", "0") != "1"
t0 = time()
G0 = groebner(modp.(vcat(hyps, eqs, nzpolys)))
consistent = !(length(G0) == 1 && isone(G0[1]))
global allok &= consistent
println("  branch hypotheses consistent (not unit ideal) = $consistent   ($(round(time()-t0, digits=1)) s)")
flush(stdout)
end
println(allok ? "PASS $CASE n=$NARG norm=$NORM" : "FAIL $CASE n=$NARG norm=$NORM")
