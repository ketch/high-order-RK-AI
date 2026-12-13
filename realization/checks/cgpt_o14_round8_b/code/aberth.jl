# Aberth-Ehrlich iteration for all roots of an acb polynomial (midpoints only), with Bini's initial points
# from the upper convex hull of log|coefficients|.
function bini_init(f, CC)
    n = degree(f)
    la = [begin
        c = coeff(f, j); a = abs(BigFloat(midpoint(real(c)))) + abs(BigFloat(midpoint(imag(c))))
        a == 0 ? -Inf : Float64(log2(a))
    end for j in 0:n]
    # upper convex hull of (j, la[j])
    hull = Int[]
    for j in 0:n
        la[j+1] == -Inf && continue
        while length(hull) >= 2
            a, b = hull[end-1], hull[end]
            # remove b if it lies below segment a-j
            if (la[b+1] - la[a+1]) * (j - a) <= (la[j+1] - la[a+1]) * (b - a)
                pop!(hull)
            else
                break
            end
        end
        push!(hull, j)
    end
    pts = typeof(CC(0))[]
    for q in 1:length(hull)-1
        a, b = hull[q], hull[q+1]
        m = b - a
        lr = (la[a+1] - la[b+1]) / m     # log2 radius
        for s in 0:m-1
            ang = 2 * pi * s / m + 2 * pi * q / n + 0.4
            push!(pts, CC(2.0)^CC(lr) * exp(CC(ang) * onei(CC)))
        end
    end
    pts
end
function aberth(f, CC; maxit = 2000, tol = nothing, strict = true)
    n = degree(f); df = derivative(f)
    xs = bini_init(f, CC)
    length(xs) == n || error("init count")
    tol === nothing && (tol = BigFloat(2)^(-(precision(CC) ÷ 3)))
    mid(x) = CC(midpoint(real(x)), midpoint(imag(x)))
    cab(x) = sqrt(BigFloat(midpoint(real(x)))^2 + BigFloat(midpoint(imag(x)))^2)
    conv = falses(n)
    for it in 1:maxit
        maxrel = BigFloat(0)
        for i in 1:n
            conv[i] && continue
            r = mid(evaluate(f, xs[i]) / evaluate(df, xs[i]))
            s = CC(0)
            for j in 1:n
                j == i && continue
                s += inv(xs[i] - xs[j])
            end
            w = mid(r / (1 - r * s))
            xs[i] = mid(xs[i] - w)
            rel = cab(w) / max(cab(xs[i]), BigFloat(2)^(-precision(CC) ÷ 4))
            rel < tol && (conv[i] = true)
            maxrel = max(maxrel, rel)
        end
        all(conv) && return xs, it
    end
    strict && error("aberth: no convergence")
    return xs, maxit + 1
end
# Aberth iteration from given approximations (all roots simultaneously); returns roots, iterations, max relative correction
function aberth_refine(f, xs0, CC; maxit = 60, tol = BigFloat(2)^(-(precision(CC) ÷ 4)))
    n = length(xs0); df = derivative(f); xs = copy(xs0)
    mid(x) = CC(midpoint(real(x)), midpoint(imag(x)))
    cab(x) = sqrt(BigFloat(midpoint(real(x)))^2 + BigFloat(midpoint(imag(x)))^2)
    conv = falses(n); maxrel = BigFloat(Inf)
    for it in 1:maxit
        maxrel = BigFloat(0)
        for i in 1:n
            r = mid(evaluate(f, xs[i]) / evaluate(df, xs[i]))
            s = CC(0)
            for j in 1:n
                j == i && continue
                s += inv(xs[i] - xs[j])
            end
            w = mid(r / (1 - r * s))
            xs[i] = mid(xs[i] - w)
            sep = minimum(cab(xs[i] - xs[j]) for j in 1:n if j != i)
            maxrel = max(maxrel, cab(w) / sep)
        end
        maxrel < tol && return xs, it, maxrel
    end
    return xs, maxit + 1, maxrel
end
