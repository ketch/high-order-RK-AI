# Newton path on the solution set of the groups 1..j: the new equations (groups j+1..j2) are led to zero along a ray, r = (1-t) r0, with least-norm steps and a correction for the earlier groups (known rank). NOTES.md, Section 3. Include after redr2.jl and dd.jl.
const FTR = Ref(false); const SS = Ref(Float64[]); const SV = Ref(Float64[])
"returns the point, its residual of all groups, number of steps, reason. n0, i0: equations and independent equations of the groups 1..j; n1: equations up to the end of the new groups"
function flow(f, g, v, n0, i0, n1; nst=2000, lmin=1e-7, tolc=1e-9, vmax=20.0, tend=1e-3, smax=.2)
    r = safe(g, v); r === nothing && return v, Inf, 0, :start; la = 1e-2; N0 = norm(r[n0+1:n1]); N = N0; J1 = nothing; k = 0; nj = 0
    while k < nst
        k += 1; if J1 === nothing; M = try jaco(f, v) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return v, norm(r), k, :jac; nj += 1; w = max.(.2, abs.(v)); M = M*Diagonal(w)
            F = svd(M[1:n0, :]); VL = F.Vt[1:i0, :]'; PL = VL*Diagonal(1 ./ F.S[1:i0])*F.U[:, 1:i0]'; MN = M[n0+1:n1, :]; MP = MN-(MN*VL)*VL'; PN = pinv(MP); J1 = (w, PL, MN, PN); SS[] = F.S; SV[] = F.V[:, i0]; end
        w, PL, MN, PN = J1; rn = r[n0+1:n1]; s = -(PN*rn); ns = norm(s); lam = min(la, 1.0, smax/ns); z = v .+ w .* (lam .* s); ok = false; q = nothing; pr = Inf
        rls = Float64[]; for c in 1:4
            q = safe(g, z); q === nothing || push!(rls, norm(q[1:n0])); q === nothing && break; rl = norm(q[1:n0]); if rl < tolc; ok = true; break; end; (rl > .5pr && c > 1) && break; pr = rl
            dl = -(PL*q[1:n0]); dn1 = PN*(MN*dl); z = z .+ w .* (dl .- dn1)
        end
        if ok; e = norm(q[n0+1:n1] .- (1-lam) .* rn)/(lam*norm(rn)); ok = e < .5; end
        if ok; v = z; r = q; N = norm(r[n0+1:n1]); J1 = nothing; la = min(1.0, lam*(e < .1 ? 2.5 : e < .25 ? 1.5 : .9)); FTR[] && k % 20 == 1 && println("     k $k N $N lambda $lam |s| $ns e $e max ", maximum(abs, v)); N < tend && return v, norm(r), k, :near; maximum(abs, v) > vmax && return v, norm(r), k, :large
        else; FTR[] && k % 5 == 0 && println("     fail k $k lambda $lam low residuals ", round.(rls, sigdigits=2), " S ", round.(SS[][[1; max(1, i0-2):min(end, i0+2)]], sigdigits=2), " direction ", [(i, round(SV[][i], digits=2)) for i in sortperm(-abs.(SV[]))[1:5]]); la = lam/3; la*ns < lmin && return v, norm(r), k, :small; end
    end
    v, norm(r), k, :steps
end
