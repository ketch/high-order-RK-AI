# Own parser for expanded integer polynomials (no parentheses, no '/'), into Nemo ZZ multivariate polynomials.
using Nemo

function parse_terms(s::AbstractString, vars::Vector{String})
    s = replace(s, r"\s" => "")
    occursin('(', s) && error("parenthesis in input")
    occursin('/', s) && error("'/' in input")
    idx = Dict(v => i for (i, v) in enumerate(vars))
    terms = Tuple{BigInt,Vector{Int}}[]
    i = 1; n = length(s)
    while i <= n
        sign = 1
        if s[i] == '+' ; i += 1 elseif s[i] == '-' ; sign = -1; i += 1 end
        j = i
        while j <= n && s[j] != '+' && s[j] != '-'
            j += 1
        end
        t = s[i:j-1]; i = j
        isempty(t) && error("empty term")
        coef = big(sign); e = zeros(Int, length(vars))
        for f in split(t, '*')
            if all(isdigit, f)
                coef *= parse(BigInt, f)
            else
                if occursin('^', f)
                    v, k = split(f, '^'); k = parse(Int, k)
                else
                    v, k = f, 1
                end
                haskey(idx, v) || error("unknown variable $v")
                e[idx[v]] += k
            end
        end
        push!(terms, (coef, e))
    end
    return terms
end

function to_poly(R, s::AbstractString, vars::Vector{String})
    C = MPolyBuildCtx(R)
    for (c, e) in parse_terms(s, vars)
        push_term!(C, base_ring(R)(c), e)
    end
    return finish(C)   # combines equal monomials
end

function read_b1(R, path, vars)
    d = Dict{String,Any}()
    for line in eachline(path)
        line = strip(line); isempty(line) && continue
        name, p = split(line, limit=2)
        try
            d[String(name)] = to_poly(R, p, vars)
        catch err
            d[String(name)] = nothing
        end
    end
    d
end
