# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module MethodTables

using WaveTimeSteppers, Printf
using WaveTimeSteppers: table, Golden, make_kernel
using Main: record

const LAWSON = (LawsonRK4(), LawsonRK43(), LawsonBS32(), LawsonCashKarp54(), LawsonDP54(), LawsonTsit54(),
                LawsonVerner.(6:9)...)
const EXPONENTIAL = (ETDHeun21(), ETDRK4(), ETDRK43(), DingKang43(), Krogstad4(), Krogstad43(), HochbruckOstermann4(), ETDRK54(), ETDRK54FSAL())
name(m) = replace(string(m), "()" => "")

# Keep a + b√d exact, including the decimals in the table of Tsitouras.
const Q = Rational{BigInt}
struct Root{d} <: Number
    a::Q
    b::Q
end
Root{d}(x::Union{Integer,Rational}) where {d} = Root{d}(x, 0)
Root{5}(x::Golden) = Root{5}(x.a + x.b/2, x.b/2)
Base.promote_rule(::Type{Root{d}}, ::Type{<:Union{Integer,Rational}}) where {d} = Root{d}
Base.:+(x::Root{d}, y::Root{d}) where {d} = Root{d}(x.a + y.a, x.b + y.b)
Base.:-(x::Root{d}) where {d} = Root{d}(-x.a, -x.b)
Base.:-(x::Root{d}, y::Root{d}) where {d} = x + (-y)
Base.:*(x::Root{d}, y::Root{d}) where {d} = Root{d}(x.a*y.a + d*x.b*y.b, x.a*y.b + x.b*y.a)
Base.:/(x::Root{d}, n::Integer) where {d} = Root{d}(x.a/n, x.b/n)
Base.iszero(x::Root) = iszero(x.a) && iszero(x.b)
Base.sqrt(x::Root{6}) = (@assert x.a == 6 && iszero(x.b); Root{6}(0, 1))
Base.BigFloat(x::Root{d}) where {d} = BigFloat(x.a) + BigFloat(x.b)*sqrt(BigFloat(d))
function Base.parse(::Type{Root{6}}, s::AbstractString)
    a, b = split(s, '.')
    return Root{6}(parse(BigInt, a*b) // big(10)^length(b))
end

decimal(x) = @sprintf("%.19e", BigFloat(x))
fraction(x) = isinteger(x) ? string(numerator(x)) : "$(numerator(x))/$(denominator(x))"
coefficient(x::Root{5}) = iszero(x.b) ? fraction(x.a) : decimal(x)
function coefficient(x::Root{6})
    iszero(x.b) && return fraction(x.a)
    r = lcm(denominator(x.a), denominator(x.b))
    p, q = numerator(r*x.a), numerator(r*x.b)
    return "($p$(q > 0 ? "+" : "-")$(isone(abs(q)) ? "" : abs(q))√6)/$r"
end

# Keep the numbering in the code. Stages 6 and 7 of Verner's order six trade places in comparison with Table 5.
function lawson(row, m)
    t = table(Root{6}, m)
    printvalue = m isa LawsonTsit54 ? decimal : coefficient
    emit(part, i, j, x) = iszero(x) && part != "c" ? nothing : row(name(m), part, i, j, printvalue(x))
    for (i, c) in pairs(t.c)
        emit("c", i, 1, c)
        for (j, a) in pairs(t.rows[i])
            emit("a", i, j, a)
        end
    end
    for (j, b) in pairs(t.b)
        emit("b", 1, j, b)
        isempty(t.defect) || emit("b*", 1, j, b - t.defect[j])
    end
    return t.rows, t.b
end

# At z = 0 every φ_j(cz) is 1/j!, even when c involves the golden ratio.
function exponential(row, m)
    t = table(m)
    function weights(label, terms, n)
        v = zeros(Root{5}, n)
        for (j, a) in terms
            v[j] = sum(Root{5}(w)/factorial(k) for (w, k, _) in a.terms; init = zero(Root{5}))
            row(name(m), 0, "$label$j", coefficient(v[j]))
        end
        return v
    end
    rows = map(eachindex(t.c)) do i
        row(name(m), 0, "c$i", coefficient(Root{5}(t.c[i])))
        weights("a$i", t.rows[i], i-1)
    end
    b = weights("b", t.b, length(t.c))
    weights("b*", t.companion, length(t.c))
    return rows, b
end

# Count actual calls after start-up, so that saved endpoint values and omitted stages count as they do in a run.
function calls(method, adaptive)
    count = Ref(0)
    problem = SemilinearProblem((rate, u, t) -> (count[] += 1; rate[1] = -u[1]))
    u = [1.0]
    s = TimeStepper(problem, u; method)
    h = 1/1024
    for i in 1:6
        count[] = 0
        if adaptive
            result = adaptive_step!(u, s, h)
            @assert result.rejected == 0
        else
            step!(u, s, h)
        end
    end
    return count[]
end

# For each tree retain A times the stage weights, its density γ and its symmetry σ.
# The coefficient of the elementary differential is (1/γ − Φ)/σ since α/n! = 1/(γσ).
# Hairer, Nørsett and Wanner (1993), II.3, Theorem 3.2, (3.11) and (3.12).
function principal_error(A, b, order)
    stage = ones(BigFloat, length(b))
    branches = [A*stage]
    sizes = [1]
    square = zero(BigFloat)
    function graft(n, left, first, repeated, w, γ, σ)
        if left == 0
            if n == order + 1
                square += ((inv(BigFloat(γ)) - sum(b .* w))/σ)^2
            else
                push!(sizes, n)
                push!(densities, γ)
                push!(symmetries, σ)
                push!(branches, A*w)
            end
            return
        end
        for j in first:length(sizes)
            sizes[j] > left && break
            k = j == first ? repeated + 1 : 1
            graft(n, left - sizes[j], j, k, w .* branches[j], γ * densities[j], σ * symmetries[j] * k)
        end
    end
    densities, symmetries = [1], [1]
    for n in 2:order+1
        graft(n, n-1, 1, 0, stage, n, 1)
    end
    return sqrt(square)
end

# Between successive stationary points the polynomial is monotone. Keep every crossing, even
# if two lie close together. Coefficients are in ascending powers.
function crossings(p, lo, hi)
    length(p) == 1 && return BigFloat[]
    critical = crossings(p[2:end] .* (1:length(p)-1), lo, hi)
    roots = BigFloat[]
    for right in (critical..., hi)
        a, b = lo, right
        s = sign(evalpoly(a, p))
        if s * evalpoly(b, p) < 0
            for _ in 1:120
                mid = (a+b)/2
                s * evalpoly(mid, p) > 0 ? (a = mid) : (b = mid)
            end
            push!(roots, (a+b)/2)
        end
        lo = right
    end
    return roots
end

function positive(x::Root{d}) where {d}
    # The larger term in absolute value fixes the sign.
    return x.a^2 > d*x.b^2 ? x.a > 0 : x.b > 0
end

# The decimals of Tsitouras fulfil the order conditions to 83 digits. What is left of a condition is no coefficient.
present(x) = abs(BigFloat(x)) > big"1e-70"

function limit(p)
    q = p[findfirst(present, p):findlast(present, p)]
    positive(first(q)) && return 0.0
    # Check that the search interval includes unstable points.
    v = BigFloat.(q)
    @assert evalpoly(big"64.0", v) > 0
    return first(crossings(v, big"0.0", big"64.0"))
end

function stability(rows, b)
    # R(z) = 1 + z bᵀ (I − zA)⁻¹ 1. Form |R(iy)|² − 1 in y² and R(−x)² − 1 in x.
    n, T = length(b), eltype(b)
    w = ones(T, n)
    r = [one(T)]
    for _ in 1:n
        push!(r, sum(b .* w))
        w = [sum((a*w[j] for (j, a) in pairs(row)); init = zero(T)) for row in rows]
    end
    indices(k) = max(0, k-n):min(k, n)
    y = [sum((-1)^(k+j)*r[j+1]*r[2k-j+1] for j in indices(2k)) for k in 1:n]
    x = [(-1)^k * sum(r[j+1]*r[k-j+1] for j in indices(k)) for k in 1:2n]
    return sqrt(limit(y)), limit(x)
end

# A root q = exp(iθ) is on the unit circle when z = (q−1)/Σ β_j q^(−j).
# Multiply by the conjugate denominator and express the numerator in cos θ,
# dividing the imaginary part by sin θ. The point q = −1 is treated separately.
function adams(m)
    β = make_kernel(m, DiagonalLinear(BigFloat[0]), BigFloat[1]).weights
    n = length(β)
    b = [rationalize(BigInt, x; tol = eps(x)) for x in β]
    @assert all(k -> sum(b[j]*(1-j)^k for j in 1:n) == 1//(k+1), 0:n-1)
    c, s = zeros(Q, n+1), zeros(Q, n+1)
    c[1] = 1
    re, im = zero(c), zero(s)
    shift(p) = [0; p[1:end-1]]
    for w in b
        # Multiply cos(jθ) + i sin θ s by q.
        u, v = shift(c) - s + shift(shift(s)), c + shift(s)
        re += w*(u-c)
        im += w*(v-s)
        c, s = u, v
    end
    # Remove the multiple zero at θ = 0 before converting to floating point.
    while iszero(sum(re))
        re = -cumsum(re)[1:end-1]
    end
    interior(p) = crossings(BigFloat.(p[1:findlast(!iszero, p)]), big"-1.0", big"1.0")
    # For both orders there is no other real-axis crossing and just one imaginary pair.
    @assert isempty(interior(im))
    x = only(interior(re))
    q = complex(x, sqrt(1-x^2))
    z = (q-1)/sum(β[j]*q^(1-j) for j in 1:n)
    return abs(z), 2/sum((-1)^(j-1)*β[j] for j in 1:n)
end

function describe(row, m, rows, b)
    n, order = length(b), method_order(m)
    pair = has_error_estimate(m)
    A = [j < i ? BigFloat(rows[i][j]) : zero(BigFloat) for i in 1:n, j in 1:n]
    weights = BigFloat.(b)
    y, x = stability(rows, b)
    error = principal_error(A, weights, order)
    largest = max(maximum(abs, A), maximum(abs, weights))
    row(name(m), order, pair ? order-1 : "", n, pair ? calls(m, true) : "", calls(m, false),
        Float64(y), Float64(x), Float64(error), Float64(largest))
end

setprecision(384) do
    record("methods", "method,order,companion,stages,adaptive,equal,imaginary,negative,error,largest") do method
        record("tableaux", "method,part,row,column,value") do row
            for m in LAWSON
                describe(method, m, lawson(row, m)...)
            end
        end
        record("weights", "method,x,name,value") do row
            for m in EXPONENTIAL
                describe(method, m, exponential(row, m)...)
            end
        end
        for m in LawsonAdamsBashforth.(3:4)
            y, x = adams(m)
            method(name(m), method_order(m), "", "", "", calls(m, false), Float64(y), Float64(x), "", "")
        end
    end
end

end
