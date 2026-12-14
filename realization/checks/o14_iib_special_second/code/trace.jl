# The determinant h (= Xi of sec6, rows y, z, Sigma y, Sigma z, Sigma_2 y, Sigma_2 z) and the reflected trace
# tau (= Psi of sec6, "The reflected trace") along a branch, from the series of n_1..n_6, c, T, s.
# Own implementation from the definitions in sec6_bb.tex and sec2_setting.tex:
#   <a,g> = int_0^1 a(t) g(1-t) dt,  <t^i,t^j> = i! j!/(i+j+1)!;  K = t - 27t^2 + ... + 429t^7;
#   D_w a = (t - w) a' + w a_1 K';  f has moments <Jf, t^j> = c^j n_j (we use f/c: moments U_j = c^(j-1) n_j);
#   phi = D_{w1} f + sigma f, w1 = 1 - cT, sigma = s;  U~ = Ann_{V6}(f, phi, Jf, Jphi);
#   H~(g,a) = <a',g> - a_1 g_1/56,  T~(g,a) = <t g', a>;  L~ = T~ H~^{-1};
#   S~ g = t g' + g - (L~g)' + (L~g)_1 K';  Psi = det(tr(L~S~) I - tr(S~) L~).
# Polynomials in the RK variable are coefficient vectors p[1..8] for t^0..t^7 with series entries.

const Kpoly = [QQ(0), QQ(1), QQ(-27), QQ(225), QQ(-825), QQ(1485), QQ(-1287), QQ(429)]   # t^0..t^7
const Gw = [54 * theta[j] + (j < 6 ? (j + 1) * theta[j+1] : 0) for j in 1:6]   # (Sigma_2 v)_1 weights

pairQ(i, j) = QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1)))

function hdet(Kf, nser::Vector, cser, Tser)
    # U_j = c^(j-1) n_j, M_j = j cT U_{j-1} - j U_j, slot 0 = theta . vector
    Ufull = Vector{Any}(undef, 7)
    for j in 1:6
        Ufull[j+1] = cser^(j - 1) * nser[j]
    end
    Ufull[1] = sum(Kf(theta[j]) * Ufull[j+1] for j in 1:6)
    w = cser * Tser
    Mfull = Vector{Any}(undef, 7)
    for j in 1:6
        Mfull[j+1] = Kf(j) * (w * Ufull[j]) - Kf(j) * Ufull[j+1]
    end
    Mfull[1] = sum(Kf(theta[j]) * Mfull[j+1] for j in 1:6)
    ell(V) = [Kf(j) * V[j] for j in 1:6]                         # (l V)_j = j V_{j-1}  (V indexed from slot 0)
    Hop(V) = vcat([sum(Kf(Gw[j]) * V[j+1] for j in 1:6)], [Kf(j * (j - 1)) * V[j-1] for j in 2:6])
    cols = [Ufull[2:7], Mfull[2:7], ell(Ufull), ell(Mfull), Hop(Ufull), Hop(Mfull)]
    M = [cols[jc][i] for i in 1:6, jc in 1:6]
    detLS(Matrix{typeof(M[1, 1])}(M))
end

# --- polynomial helpers (vectors of series, index 1 = t^0) ---
function pderiv(Kf, p)
    [Kf(i) * p[i+1] for i in 1:length(p)-1]
end
function pJ(Kf, p)   # int_0^t
    vcat([zeroLS(Kf)], [Kf(QQ(1, i)) * p[i] for i in 1:length(p)])
end
function pair(Kf, a, g)   # <a, g>
    acc = nothing
    for i in 0:length(a)-1, j in 0:length(g)-1
        (iszeroLS(a[i+1]) || iszeroLS(g[j+1])) && continue
        term = Kf(pairQ(i, j)) * (a[i+1] * g[j+1])
        acc = acc === nothing ? term : acc + term
    end
    acc === nothing ? zeroLS(Kf) : acc
end
padto(p, n, z) = vcat(p, [z for _ in 1:max(0, n - length(p))])

function tauLS(Kf, nser::Vector, cser, Tser, sser)
    Z = nser[1] - nser[1]
    U = [cser^(j - 1) * nser[j] for j in 1:6]
    fco = [sum(Kf(Minv[i, j]) * U[j] for j in 1:6) for i in 1:6]   # f/c: coefficients of t^1..t^6
    f = vcat([Z], fco)                                               # index 1 = t^0
    w1 = constLS(Kf, one(Kf)) - cser * Tser
    Kp = [constLS(Kf, Kf(x)) for x in Kpoly]
    Kd = pderiv(Kf, Kp)                                              # K' (t^0..t^6)
    function Dop(wv, a)       # (t - w) a' + w a_1 K'
        ad = pderiv(Kf, a)    # t^0..t^5
        out = [Z for _ in 1:8]
        for i in 1:length(ad)
            out[i+1] = out[i+1] + ad[i]        # t * a'
            out[i] = out[i] - wv * ad[i]       # -w a'
        end
        for i in 1:length(Kd)
            out[i] = out[i] + (wv * a[2]) * Kd[i]
        end
        out
    end
    phi = Dop(w1, f)
    fpad = padto(f, 8, Z)
    for i in 1:8
        phi[i] = phi[i] + sser * fpad[i]
    end
    @assert iszeroLS(phi[1]) && iszeroLS(phi[8])
    phi = phi[1:7]
    # annihilator of f, phi, Jf, Jphi in V6: g = sum_{j=1}^6 g_j t^j
    funcs = [f, phi, pJ(Kf, f), pJ(Kf, phi)]
    A = [begin
        a = funcs[r]
        acc = Z
        for i in 0:length(a)-1
            iszeroLS(a[i+1]) && continue
            acc = acc + Kf(pairQ(i, j)) * a[i+1]
        end
        acc
    end for r in 1:4, j in 1:6]
    # kernel: Gauss-Jordan with pivots of least valuation; two free columns
    Am = copy(A)
    pivs = Tuple{Int,Int}[]          # (row, column)
    usedr = Int[]; usedc = Int[]
    for r in 1:4
        best = (0, 0); bv = typemax(Int)
        for i in 1:4, j in 1:6
            (i in usedr || j in usedc) && continue
            if !iszeroLS(Am[i, j]) && Am[i, j].val < bv
                bv = Am[i, j].val; best = (i, j)
            end
        end
        @assert best[1] > 0 "annihilator rank"
        i0, j0 = best
        push!(pivs, best); push!(usedr, i0); push!(usedc, j0)
        pinv = inv(Am[i0, j0])
        for l in 1:6
            Am[i0, l] = Am[i0, l] * pinv
        end
        for i in 1:4
            i == i0 && continue
            fct = Am[i, j0]
            for l in 1:6
                Am[i, l] = Am[i, l] - fct * Am[i0, l]
            end
        end
    end
    free = [j for j in 1:6 if !(j in usedc)]
    gs = Vector{Vector{Any}}()
    for fj in free
        g = Any[Z for _ in 1:8]                    # t^0..t^7, g_j at index j+1
        g[fj+1] = constLS(Kf, one(Kf))
        for (i0, pj) in pivs
            g[pj+1] = -Am[i0, fj]
        end
        push!(gs, g)
    end
    # check: g annihilates the four functionals
    for g in gs, r in 1:4
        @assert iszeroLS(pair(Kf, funcs[r], g[1:7]))
    end
    a_s = [f, phi]
    Hp(gv, a) = pair(Kf, pderiv(Kf, a), gv[1:7]) - Kf(QQ(1, 56)) * (a[2] * gv[2])
    Tp(gv, a) = begin
        tg = [Z for _ in 1:8]
        for j in 1:7
            tg[j] = Kf(j - 1) * gv[j]
        end
        pair(Kf, tg[1:7], a)
    end
    Hm = [Hp(gs[i], a_s[kk]) for i in 1:2, kk in 1:2]
    Tm = [Tp(gs[i], a_s[kk]) for i in 1:2, kk in 1:2]
    detH = Hm[1, 1] * Hm[2, 2] - Hm[1, 2] * Hm[2, 1]
    idet = inv(detH)
    Hinv = [Hm[2, 2]*idet -Hm[1, 2]*idet; -Hm[2, 1]*idet Hm[1, 1]*idet]
    mul2(X, Y) = [X[i, 1] * Y[1, j] + X[i, 2] * Y[2, j] for i in 1:2, j in 1:2]
    Lm = mul2(Tm, Hinv)
    # S g_i
    Sg = Vector{Vector{Any}}()
    for i in 1:2
        Lg = [Lm[i, 1] * gs[1][r] + Lm[i, 2] * gs[2][r] for r in 1:8]
        dg = pderiv(Kf, gs[i])
        out = [Z for _ in 1:8]
        for r in 1:7
            out[r+1] = out[r+1] + dg[r]          # t g'
        end
        for r in 1:8
            out[r] = out[r] + gs[i][r]           # + g
        end
        dL = pderiv(Kf, Lg)
        for r in 1:7
            out[r] = out[r] - dL[r]              # - (Lg)'
        end
        for r in 1:7
            out[r] = out[r] + Lg[2] * Kd[r]      # + (Lg)_1 K'
        end
        push!(Sg, out)
    end
    SH = [Hp(Sg[i], a_s[kk]) for i in 1:2, kk in 1:2]
    Sm = mul2(SH, Hinv)
    x = Sm[1, 1] + Sm[2, 2]
    LS2 = mul2(Lm, Sm)
    b0 = LS2[1, 1] + LS2[2, 2]
    Bm = [b0-x*Lm[1, 1] -x*Lm[1, 2]; -x*Lm[2, 1] b0-x*Lm[2, 2]]
    tau = Bm[1, 1] * Bm[2, 2] - Bm[1, 2] * Bm[2, 1]
    (tau = tau, detH = detH, Sg = Sg, gs = gs)
end
