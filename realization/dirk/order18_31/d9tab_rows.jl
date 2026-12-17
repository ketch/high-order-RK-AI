# rowsfor (see d9tab.jl)
function rowsfor(Z, nus, xs, ks, ords)
    best = nothing
    for MM in (Z.M2, Matrix(Z.M2')), perm in ([1,2], [2,1])
        F = eigen(MM); real(F.values[1]) == F.values[1] || continue; lam = real.(F.values)[perm]; V = real.(F.vectors)[:, perm]
        nf = [Z.P*V[:,1], Z.P*V[:,2]]
        nu = [Z.nu; nf; nus]; x = [Z.x; lam; xs]; k = [Z.k; 0.0; 0.0; ks]; ord = [99,2,3,4,5,5,6,6,7,7,8,8, ords...]
        r, A, err = tableauR(nu, ord, x, k, length(ord)); (best === nothing || err < best[3]) && (best = (r, A, err, perm))
    end
    best
end
