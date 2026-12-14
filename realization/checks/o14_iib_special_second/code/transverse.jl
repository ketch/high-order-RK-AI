# Transverse centres ed, uc, ns, di, ti, dz, tz of the IIbeta source curve, verified with our own equations
# (base.jl) over the residue algebras of the supports in ChatGPT's centres.json (used as candidate data only).
# For each group: all six rows and the boundary equation vanish; the 7x7 Jacobian is a unit (Hensel: one simple
# characteristic-zero point per root of the support, distinct for distinct roots); dk along the germ is a unit
# (the opening varies); the guards k(k-1)X Delta D T c are units or vanish to order one only at the centre; the
# orders of X, E3, n6, D, u, T, c, Delta at the place (columns of count.py) and the determinant credit b by the
# local rules of lem:iib-local.
include("base.jl")
include("modalg.jl")

const centres = read_centres(ARGS[1])

# chart rows: di (slot D = W = 1/D, slot b = b/D), ti (slot T = V = 1/T, slot s = s/T, slot b = b/T)
function chart_rows(tag)
    tag in ("di",) || tag in ("ti",) || return ROWS
    out = typeof(k)[]
    for r in ROWS
        if tag == "di"
            A1 = lincoef(r, VD); A0b = const0(r, [VD])
            A2 = lincoef(A0b, VB); A0 = const0(A0b, [VB])
            @assert iszero(lincoef(A1, VB))
            push!(out, A1 + b * A2 + D * A0)       # D-slot = W, b-slot = b'
        else
            B1 = lincoef(r, VT); B2 = lincoef(r, VS); B3 = lincoef(r, VB); B0 = const0(r, [VT, VS, VB])
            @assert r == T * B1 + s * B2 + b * B3 + B0
            push!(out, B1 + s * B2 + b * B3 + T * B0)  # T-slot = V
        end
    end
    out
end

function boundary_poly(tag)
    tag == "ed" && return E3
    tag == "ns" && return N6
    tag == "uc" && return CC.u
    tag == "di" && return D
    tag == "ti" && return T
    tag == "dz" && return D
    tag == "tz" && return T
    error(tag)
end

# physical functions in chart variables (as polynomials, with the pole order removed for the chart variable)
# returns (poly in slots, shift) meaning f = poly * W^shift (di) or V^shift (ti)
function chart_fun(tag, f)
    if tag == "di"
        d = degree(f, VD)
        # f(D) = sum f_i D^i = W^{-d} sum f_i W^{d-i}
        g = sum(coeff(f, [VD], [i]) * D^(d - i) for i in 0:d)
        return g, -d
    elseif tag == "ti"
        d = degree(f, VT)
        g = sum(coeff(f, [VT], [i]) * T^(d - i) for i in 0:d)
        return g, -d
    end
    f, 0
end

function check_group(tag)
    arr = centres[tag]
    h = polyFromAsc(arr[1])
    G = Alg(h)
    N = degree(h)
    Z = zero(G.A)
    dat = [el(G, polyFromAsc(a)) for a in arr[2:end]]
    @assert lift(dat[1]) == yv "k is the algebra generator"
    R = chart_rows(tag)
    RP = [Prep(r) for r in R]
    local vals
    if tag in ("ed", "uc", "ns")
        vals = dat                       # k X D T s b c
    elseif tag == "di"
        kk_, XX_, TT_, ss_, cc_ = dat
        vals = [kk_, XX_, Z, TT_, ss_, Z, cc_]
        # solve b' from the chart row 3 (linear in b' with coefficient -n3)
        r3 = R[3]
        a1 = evA(G, Prep(lincoef(r3, VB)), vals); a0 = evA(G, Prep(const0(r3, [VB])), vals)
        @assert isunitA(G, a1)
        vals[6] = -a0 * inv(a1)
    elseif tag == "ti"
        kk_, XX_, DD_, cc_ = dat
        vals = [kk_, XX_, DD_, Z, Z, Z, cc_]
        # rows are linear in (s', b'); solve from two rows with unit determinant
        done = false
        for (i1, i2) in ((4, 5), (3, 4), (5, 6), (3, 5))
            M = [evA(G, Prep(lincoef(R[i], v)), vals) for i in (i1, i2), v in (VS, VB)]
            rhs = [-evA(G, Prep(const0(R[i], [VS, VB])), vals) for i in (i1, i2)]
            if isunitA(G, detA(G, M))
                sol = solveA(G, M, rhs)
                vals[5], vals[6] = sol
                done = true
                break
            end
        end
        @assert done
    elseif tag == "dz"
        kk_, XX_, TT_, ss_, bb_ = dat
        vals = [kk_, XX_, Z, TT_, ss_, bb_, Z]
    elseif tag == "tz"
        kk_, XX_, DD_, ss_, bb_ = dat
        vals = [kk_, XX_, DD_, Z, ss_, bb_, Z]
    end
    bnd = boundary_poly(tag)
    report = String[]
    if tag in ("dz", "tz")
        # rows 2..6 do not involve c at the centre; check them with the boundary, then row 1 as a sextic in c
        for j in 2:6
            @assert iszeroA(G, evA(G, RP[j], vals)) "row $j"
        end
        @assert iszeroA(G, evA(G, Prep(bnd), vals))
        vars6 = [VK, VX, VD, VT, VS, VB]
        eqs = vcat(R[2:6], [bnd])
        J6 = [evA(G, Prep(derivative(e, v)), vals) for e in eqs, v in vars6]
        @assert isunitA(G, detA(G, J6)) "6x6 Jacobian"
        # c enters rows 2..6 only through D*T*n0 in row 2: derivative in c vanishes at the centre
        for j in 2:6
            @assert iszeroA(G, evA(G, Prep(derivative(R[j], VC)), vals)) "row $j depends on c at the centre"
        end
        # row 1 at the centre as a polynomial in c
        r1 = R[1]
        cs = [evA(G, Prep(coeff(r1, [VC], [i])), vals) for i in 0:degree(r1, VC)]
        while iszeroA(G, cs[end]); pop!(cs); end
        dc = length(cs) - 1
        @assert dc == 6 "row 1 degree in c"
        @assert isunitA(G, cs[1]) && isunitA(G, cs[end])
        # discriminant of the sextic over A: resultant with derivative via Sylvester determinant
        nP = dc
        dcs = [i * cs[i+1] for i in 1:dc]
        S = fill(Z, 2nP - 1, 2nP - 1)
        for i in 1:nP-1, j in 0:nP
            S[i, i+j] = cs[nP-j+1]
        end
        for i in 1:nP, j in 0:nP-1
            S[nP-1+i, i+j] = dcs[nP-j]
        end
        @assert isunitA(G, detA(G, S)) "discriminant of the sextic in c"
        # units at the centre
        units = Dict("k" => k, "k-1" => k - 1, "X" => X, "Delta" => Delta, "E3" => E3, "n6" => N6, "u" => CC.u)
        tag == "dz" ? (units["T"] = T) : (units["D"] = D)
        for (nm, f) in units
            @assert isunitA(G, evA(G, Prep(f), vals)) "unit $nm"
        end
        # T, s, b regular: T = tn/u with u unit
        push!(report, "$tag centres $N, each with 6 distinct nonzero finite scales: $(6N) simple places; v($(tag=="dz" ? "D" : "T"))=1, others 0; b=0")
        return 6N, report
    end
    # generic transverse case
    for j in 1:6
        @assert iszeroA(G, evA(G, RP[j], vals)) "row $j"
    end
    bndc = tag in ("di", "ti") ? bnd : bnd
    @assert iszeroA(G, evA(G, Prep(bndc), vals)) "boundary"
    eqs = vcat(R, [bndc])
    vars7 = [VK, VX, VD, VT, VS, VB, VC]
    J7 = [evA(G, Prep(derivative(e, v)), vals) for e in eqs, v in vars7]
    dJ = detA(G, J7)
    @assert isunitA(G, dJ) "7x7 Jacobian"
    # tangent with d(boundary) = 1: v = J^{-1} e_7; dk = cofactor/det
    tang = solveA(G, J7, [i == 7 ? one(G.A) : Z for i in 1:7])
    @assert isunitA(G, tang[1]) "dk not a unit"
    # derivative along the germ of a function f (polynomial in chart slots)
    dalong(f) = sum(evA(G, Prep(derivative(f, v)), vals) * tang[i] for (i, v) in enumerate(vars7))
    # orders of the physical functions
    funs = [("X", X), ("E3", E3), ("n6", N6), ("D", D), ("u", CC.u), ("T", T), ("c", c), ("Delta", Delta)]
    ords = Int[]
    for (nm, f) in funs
        g, sh = chart_fun(tag, f)
        if nm == "D" && tag == "di"
            g, sh = one(QR), -1   # D = 1/W, W the boundary (order 1)
            push!(ords, -1); continue
        end
        if nm == "T" && tag == "ti"
            push!(ords, -1); continue
        end
        val = evA(G, Prep(g), vals)
        if isunitA(G, val)
            push!(ords, sh)
        else
            @assert iszeroA(G, val) "$nm neither unit nor zero on the whole support"
            dv = dalong(g)
            @assert isunitA(G, dv) "$nm vanishes to order > 1"
            push!(ords, sh + 1)
        end
    end
    # k, k-1 units (opening not at 0, 1); s and b regular (finite coordinates) except in the ti chart
    for (nm, f) in (("k", k), ("k-1", k - 1))
        @assert isunitA(G, evA(G, Prep(f), vals)) nm
    end
    # o_P: some n_j unit (c unit)
    some_unit = any(isunitA(G, evA(G, Prep(NU[j]), vals)) for j in 1:6)
    nunit = [isunitA(G, evA(G, Prep(NU[j]), vals)) for j in 1:6]
    @assert any(nunit)
    @assert ords[7] == 0 "c unit"
    oP = 0
    vw = ords[7] + ords[6]           # v(cT)
    bval = 6oP - max(0, -vw)
    if tag == "di"
        # rule (ii): 1 - omega_1 = cT regular, sigma = s regular (finite coordinate in this chart), cD pole of order 1
        @assert vw >= 0
        bval += 2 * (-(ords[7] + ords[4]))
    end
    if tag == "ti"
        # s = s'/V, b = b'/V: s has a pole unless s' = 0; report
        sp = vals[5]
        push!(report, "ti: s' unit on whole support: $(isunitA(G, sp)); zero: $(iszeroA(G, sp))")
    end
    push!(report, "$tag transverse $N simple places; orders X E3 n6 D u T c Delta = $(join(ords, " ")); n_j unit pattern $(Int.(nunit)); b = $bval")
    return N, report, ords, bval
end

function main()
    tot = Dict{String,Any}()
    for tag in ("ed", "uc", "ns", "di", "ti", "dz", "tz")
        t0 = time()
        res = check_group(tag)
        for l in res[2]
            println(l)
        end
        println("   time $(round(time()-t0, digits=1)) s")
        flush(stdout)
    end
end
main()
