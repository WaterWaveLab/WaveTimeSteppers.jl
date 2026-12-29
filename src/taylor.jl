# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export TaylorJet, taylor_eval, TaylorMethod

# Temporaries in one evaluation of the remainder live only until the
# next coefficient is extracted. Each field has its own storage within
# its stepper. Standalone jets always own their results.
mutable struct TaylorWorkspace{T}
    const buffers::Vector{Vector{T}}
    const capacity::Int
    used::Int
end
TaylorWorkspace(T, n) = TaylorWorkspace(Vector{T}[], n + 1, 0)

"""
    TaylorJet(coeffs::Vector{T}) where T <: Number
    TaylorJet(value::Number, order::Integer)

Represent a polynomial in a real increment with ordinary power coefficients
in ascending order. The vector stores the value followed by derivatives
divided by their factorials. The second constructor gives a constant with
space through the requested degree. Operations truncate at the larger
input degree, extending a shorter polynomial by zeros. Conjugation acts
on the coefficients. Division requires a nonzero constant denominator.

The recurrences follow [Hairer, Nørsett and Wanner (1993)](@cite:Hairer1993a),
§I.8, equations (8.17) to (8.20), and [Barrio (2016)](@cite:Skokos2016a),
pp. 85–86. Use analytic branches of the elementary functions at the
expansion point. Integer powers also work at a zero of the polynomial.

```jldoctest
julia> using WaveTimeSteppers

julia> t = TaylorJet([0.0, 1.0, 0.0, 0.0]);

julia> sin(t).coeffs == [0, 1, 0, -1/6]
true
```
"""
struct TaylorJet{T<:Number} <: Number
    coeffs::Vector{T}
    workspace::Union{Nothing,TaylorWorkspace{T}}
    function TaylorJet{T}(c::Vector{T}, workspace = nothing) where {T<:Number}
        isempty(c) && throw(ArgumentError("supply at least the constant Taylor coefficient"))
        new{T}(c, workspace)
    end
end
Base.show(io::IO, a::TaylorJet) = print(io, "TaylorJet(", a.coeffs, ")")
TaylorJet(c::Vector{T}) where {T<:Number} = TaylorJet{T}(c)
function TaylorJet(a::Number, order::Integer)
    order >= 0 || throw(ArgumentError("choose a nonnegative polynomial degree"))
    c = zeros(typeof(a), order + 1)
    c[1] = a
    TaylorJet(c)
end

Base.convert(::Type{TaylorJet{T}}, a::Number) where {T} = TaylorJet(T[a])
Base.convert(::Type{TaylorJet{T}}, a::TaylorJet) where {T} = TaylorJet(T.(a.coeffs))
Base.convert(::Type{TaylorJet{T}}, a::TaylorJet{T}) where {T} = a
Base.zero(::Type{TaylorJet{T}}) where {T} = TaylorJet(T[0])
Base.one(::Type{TaylorJet{T}}) where {T} = TaylorJet(T[1])
function jet_result(a::TaylorJet, ::Type{T}, n = length(a.coeffs)) where {T}
    w = a.workspace
    w isa TaylorWorkspace{T} || return TaylorJet(Vector{T}(undef, n))
    w.used += 1
    if w.used > length(w.buffers)
        push!(w.buffers, Vector{T}(undef, w.capacity))
    end
    TaylorJet{T}(resize!(w.buffers[w.used], n), w)
end
function jet_constant(a, value)
    result = jet_result(a, typeof(value))
    fill!(result.coeffs, zero(value))
    result.coeffs[1] = value
    result
end
Base.zero(a::TaylorJet{T}) where {T} = jet_constant(a, zero(T))
Base.one(a::TaylorJet{T}) where {T} = jet_constant(a, one(T))
Base.iszero(a::TaylorJet) = all(iszero, a.coeffs)
Base.isfinite(a::TaylorJet) = all(isfinite, a.coeffs)
function jet_map(f, a)
    result = jet_result(a, typeof(f(first(a.coeffs))))
    result.coeffs .= f.(a.coeffs)
    result
end
Base.real(a::TaylorJet) = jet_map(real, a)
Base.imag(a::TaylorJet) = jet_map(imag, a)
Base.conj(a::TaylorJet) = jet_map(conj, a)
Base.abs2(a::TaylorJet) = real(conj(a) * a)
Base.:+(a::TaylorJet) = a
Base.:-(a::TaylorJet) = jet_map(-, a)

@inline jet_coefficient(a::TaylorJet{T}, k) where {T} =
    k < length(a.coeffs) ? a.coeffs[k+1] : zero(T)

function jet_sum(op, a::TaylorJet, b::TaylorJet)
    T = promote_type(eltype(a.coeffs), eltype(b.coeffs))
    result = jet_result(a, T, max(length(a.coeffs), length(b.coeffs)))
    for i in eachindex(result.coeffs)
        result.coeffs[i] = op(jet_coefficient(a, i-1), jet_coefficient(b, i-1))
    end
    result
end
Base.:+(a::TaylorJet, b::TaylorJet) = jet_sum(+, a, b)
Base.:-(a::TaylorJet, b::TaylorJet) = jet_sum(-, a, b)
function Base.:+(a::TaylorJet{T}, b::Number) where {T<:Number}
    result = jet_result(a, promote_type(T, typeof(b)))
    copyto!(result.coeffs, a.coeffs)
    result.coeffs[1] += b
    result
end
Base.:+(a::Number, b::TaylorJet) = b + a
Base.:-(a::TaylorJet, b::Number) = a + (-b)
Base.:-(a::Number, b::TaylorJet) = (-b) + a

function Base.:*(a::TaylorJet{T}, b::TaylorJet{S}) where {T<:Number,S<:Number}
    x, y = a.coeffs, b.coeffs
    R = promote_type(T, S)
    result = jet_result(a, R, max(length(x), length(y)))
    c = fill!(result.coeffs, zero(R))
    for i in eachindex(x), j in 1:min(length(y), length(c) - i + 1)
        c[i+j-1] += x[i] * y[j]
    end
    result
end
Base.:*(a::TaylorJet, b::Number) = jet_map(x -> x*b, a)
Base.:*(a::Number, b::TaylorJet) = b * a

function Base.:/(a::TaylorJet, b::TaylorJet)
    y = b.coeffs
    iszero(y[1]) && throw(DomainError(y[1], "expand where the denominator is nonzero"))
    c₀ = first(a.coeffs) / y[1]
    result = jet_result(b, typeof(c₀), max(length(a.coeffs), length(y)))
    c = result.coeffs
    c[1] = c₀
    for i in 2:length(c)
        s = jet_coefficient(a, i-1)
        for j in 2:min(i, length(y))
            s -= y[j] * c[i-j+1]
        end
        c[i] = s / y[1]
    end
    result
end
function Base.:/(a::TaylorJet, b::Number)
    iszero(b) && throw(DomainError(b, "divide a Taylor polynomial by a nonzero number"))
    jet_map(x -> x/b, a)
end
Base.:/(a::Number, b::TaylorJet) = jet_constant(b, a) / b
Base.inv(a::TaylorJet) = one(first(a.coeffs)) / a

function Base.:^(a::TaylorJet, n::Integer)
    if n < 0
        reciprocal = inv(a)
        return reciprocal^(-(n + 1)) * reciprocal
    end
    iszero(n) && return one(a)
    n == 1 && return a
    half = a^(n ÷ 2)
    square = half * half
    isodd(n) ? square * a : square
end

# For y = xᵅ, compare coefficients in x y′ = α x′ y.
function jet_power(a::TaylorJet, α, initial)
    x = a.coeffs
    iszero(x[1]) && throw(DomainError(x[1], "expand a fractional power away from a zero"))
    result = jet_result(a, typeof(initial))
    y = result.coeffs
    y[1] = initial
    for n in 1:length(x)-1
        s = zero(initial)
        for j in 1:n
            s += (α * j - (n - j)) * x[j+1] * y[n-j+1]
        end
        y[n+1] = s / (n * x[1])
    end
    result
end
jet_real_power(a, α) = isinteger(α) ? a^Int(α) : jet_power(a, α, first(a.coeffs)^α)
Base.:^(a::TaylorJet, α::Real) = jet_real_power(a, α)
Base.:^(a::TaylorJet, α::Rational) = jet_real_power(a, α)
Base.sqrt(a::TaylorJet) = jet_power(a, 1//2, sqrt(first(a.coeffs)))

function Base.exp(a::TaylorJet)
    x = a.coeffs
    initial = exp(x[1])
    result = jet_result(a, typeof(initial))
    y = result.coeffs
    y[1] = initial
    for n in 1:length(x)-1
        s = zero(initial)
        for j in 1:n
            s += j * x[j+1] * y[n-j+1]
        end
        y[n+1] = s / n
    end
    result
end

function Base.log(a::TaylorJet)
    x = a.coeffs
    iszero(x[1]) && throw(DomainError(x[1], "expand the logarithm away from a zero"))
    initial = log(x[1])
    result = jet_result(a, typeof(initial))
    y = result.coeffs
    y[1] = initial
    for n in 1:length(x)-1
        s = zero(initial)
        for j in 1:n-1
            s += j * y[j+1] * x[n-j+1]
        end
        y[n+1] = (x[n+1] - s / n) / x[1]
    end
    result
end

function jet_sincos(a, hyperbolic)
    x = a.coeffs
    s₀, c₀ = hyperbolic ? (sinh(x[1]), cosh(x[1])) : sincos(x[1])
    sine, cosine = jet_result(a, typeof(s₀)), jet_result(a, typeof(c₀))
    s, c = sine.coeffs, cosine.coeffs
    s[1], c[1] = s₀, c₀
    for n in 1:length(x)-1
        v, w = zero(s₀), zero(c₀)
        for j in 1:n
            d = j * x[j+1]
            v += d * c[n-j+1]
            w += d * s[n-j+1]
        end
        s[n+1] = v / n
        c[n+1] = (hyperbolic ? w : -w) / n
    end
    sine, cosine
end
Base.sincos(a::TaylorJet) = jet_sincos(a, false)
Base.sin(a::TaylorJet) = first(sincos(a))
Base.cos(a::TaylorJet) = last(sincos(a))
Base.tan(a::TaylorJet) = /(sincos(a)...)
Base.sinh(a::TaylorJet) = first(jet_sincos(a, true))
Base.cosh(a::TaylorJet) = last(jet_sincos(a, true))
Base.tanh(a::TaylorJet) = /(jet_sincos(a, true)...)

function Base.abs(a::TaylorJet)
    x = a.coeffs
    x0 = x[1]
    if eltype(x) <: Real
        iszero(x0) && throw(DomainError(x0, "expand abs(TaylorJet) away from zero"))
        return x0 > 0 ? copy_jet(a) : -a
    end
    r = TaylorJet(real.(x))
    im_j = TaylorJet(imag.(x))
    return sqrt(r * r + im_j * im_j)
end

function copy_jet(a::TaylorJet)
    result = jet_result(a, eltype(a.coeffs))
    copyto!(result.coeffs, a.coeffs)
    return result
end

"""
    taylor_eval(jet::TaylorJet, h::Number)

Evaluate the truncated series at increment `h` by Horner's rule. The
coefficients use the normalization of
[Hairer, Nørsett and Wanner (1993)](@cite:Hairer1993a), §I.8.
Supply an increment from the expansion
point in the same units as the independent variable.

```jldoctest
julia> using WaveTimeSteppers

julia> taylor_eval(TaylorJet([1, 2, 3]), 1//2)
11//4
```
"""
function taylor_eval(jet::TaylorJet, h::Number)
    c = jet.coeffs
    v = last(c)
    for i in length(c)-1:-1:1
        v = v * h + c[i]
    end
    v
end

"""
    TaylorMethod(; order = 20)

Integrate a smooth semilinear equation by recursively computing the
coefficients of its solution in powers of elapsed time. The rule
`u[k+1] = (L u[k] + N[k])/(k+1)` follows
[Hairer, Nørsett and Wanner (1993)](@cite:Hairer1993a), §I.8.
Write the remainder using generic
arithmetic, broadcasts and elementary functions on [`TaylorJet`](@ref)
values, including the time argument. A constant rate can be a scalar.
Treat these arguments and any intermediate jets as temporary work
arrays. Copy their coefficients before keeping them beyond a rate call.
The state may be an array or a tuple or named tuple of arrays. Choose
a diagonal, paired, dense or absent linear part.

The last two coefficients predict an initial step as in the TIDES
discussion by [Barrio (2016)](@cite:Skokos2016a), p. 83. The order stays
fixed. The adaptive controller uses the last retained term, which can
vanish by symmetry. Bound the step when a coefficient may vanish and
check the result at higher order. See also
[Gerlach, Eggl and Skokos (2012)](@cite:Gerlach2012), §3.3.
The method is explicit, so stiff decay
can require small steps. Use `setprecision` before constructing a
`BigFloat` problem and keep guard digits beyond the target accuracy.
Interpolation evaluates the accepted polynomial without new rate calls.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> (r .= -u .^ 2));

julia> u = [1.0];

julia> run = evolve!(u, p, 0.1; method = TaylorMethod(), step = 0.1);

julia> interpolate!(similar(u), run.stepper, 0.05)[1] ≈ 1/1.05
true
```
"""
struct TaylorMethod <: TimeMethod
    order::Int
    function TaylorMethod(; order::Integer = 20)
        order >= 1 || throw(ArgumentError("choose a positive order for Taylor integration"))
        new(order)
    end
end
Base.show(io::IO, m::TaylorMethod) = print(io, "TaylorMethod(order = ", m.order, ")")
needs_rotation(::TaylorMethod) = false
method_order(m::TaylorMethod) = m.order
has_error_estimate(::TaylorMethod) = true

mutable struct TaylorStages{S,J,C}
    const order::Int
    polynomial::J
    accepted::J
    const jet_rates::J
    const rates::Tuple{S}
    const time::TaylorJet{C}
    const current::S
    const linear::S
    known::Bool
    ready::Bool
end

function jet_field(x, n, previous = nothing)
    T = eltype(x)
    a = similar(x, TaylorJet{T})
    w = previous === nothing ? TaylorWorkspace(T, n) : first(previous).workspace
    for i in eachindex(a)
        a[i] = TaylorJet{T}(sizehint!([zero(T)], n+1), w)
    end
    a
end
jet_state(u::AbstractArray, n, previous = nothing) = jet_field(u, n, previous)
jet_state(u::Union{Tuple,NamedTuple}, n) = map(x -> jet_field(x, n), u)
jet_state(u::Union{Tuple,NamedTuple}, n, previous) = map((x, y) -> jet_field(x, n, y), u, previous)

function make_kernel(m::TaylorMethod, L::LinearPart, u)
    L isa OperatorLinear && throw(ArgumentError(
        "use a diagonal, paired or matrix linear part with TaylorMethod, or use SDC with OperatorLinear"))
    u isa Union{AbstractArray,Tuple,NamedTuple} || throw(ArgumentError(
        "use an array or a tuple of arrays so the Taylor method can replace each entry by a polynomial"))
    C = clock_type(real_type(u))
    n = m.order
    polynomial = jet_state(u, n)
    time = TaylorJet{C}(zeros(C, n+1), TaylorWorkspace(C, n))
    TaylorStages(n, polynomial, jet_state(u, n, polynomial), jet_state(u, 0), (new_state(u),),
                 time, new_state(u), new_state(u), false, false)
end

method_order(k::TaylorStages) = k.order
error_order(k::TaylorStages) = k.order
forget!(k::TaylorStages) = (k.known = k.ready = false; nothing)
probe_problem!(u, s::TimeStepper, ::TaylorStages) = check_problem!(u, s)
function start_rate!(k::TaylorStages, p, u, t, keep::Bool)
    keep && k.known || p.nonlinear!(only(k.rates), u, t)
    k.known = keep
    only(k.rates)
end
function accept!(k::TaylorStages, L, u, v, h, reusable)
    k.accepted, k.polynomial = k.polynomial, k.accepted
    forget!(k)
end

# Build the coefficients once per expansion point, also for a rejected
# step. Apply L to one ordinary coefficient field at a time. This avoids
# matrix products of jets and handles callbacks that assign constants.
function taylor_series!(k, p, u, t)
    k.ready && return
    each_field(k.polynomial, u) do jets, values
        for i in eachindex(jets, values)
            resize!(jets[i].coeffs, 1)[1] = values[i]
        end
    end
    # Use the ordinary initial rate already checked by the stepper.
    apply_linear!(k.current, p.linear, u)
    add_state!(k.current, true, start_rate!(k, p, u, t, true))
    each_field(k.polynomial, k.current) do jets, c
        for i in eachindex(jets, c)
            push!(jets[i].coeffs, c[i])
        end
    end
    time = resize!(k.time.coeffs, 2)
    time[1], time[2] = t, one(t)
    for j in 2:k.order
        each_field(a -> (first(a).workspace.used = 0), k.polynomial)
        k.time.workspace.used = 0
        p.nonlinear!(k.jet_rates, k.polynomial, k.time)
        apply_linear!(k.linear, p.linear, k.current)
        # A rate entry may reference another component of the solution.
        # Read all rates before extending any input polynomial.
        each_field(k.current, k.linear, k.jet_rates) do c, linear, rates
            for i in eachindex(c, linear, rates)
                c[i] = (linear[i] + jet_coefficient(rates[i], j-1)) / j
            end
        end
        each_field(k.polynomial, k.current) do jets, c
            for i in eachindex(jets, c)
                push!(jets[i].coeffs, c[i])
            end
        end
        push!(time, zero(t))
    end
    k.ready = true
    return nothing
end

function first_trial_generic(u, s::TimeStepper{T}, k::TaylorStages, remaining, max_step, rtol, atol) where {T}
    taylor_series!(k, s.problem, u, current_time(s))
    h = min(abs(remaining), max_step)
    for j in max(1, k.order-1):k.order
        each_field((a, x) -> (a .= jet_coefficient.(x, j)), s.estimate, k.polynomial)
        d = scaled_error(s.estimate, u, u, atol, rtol)
        if isfinite(d) && d > 0
            h = min(h, T(9)/10 * d^(-one(T)/j))
        end
    end
    h
end

function _taylor_scaled_term(c, h, order::Int)
    (iszero(c) || iszero(h)) && return zero(c)
    W = promote_type(real(typeof(c)), Float64)
    val = typeof(c) <: Complex ? Complex{W}(c) : W(c)
    wh = W(h)
    for _ in 1:order
        val *= wh
    end
    return typeof(c)(val)
end

function trial!(v, est, k::TaylorStages, p::SemilinearProblem, u, t, h, keep)
    # Sampling a previous step must survive an unsuccessful later trial.
    keep && taylor_series!(k, p, u, t.first)
    series = keep ? k.polynomial : k.accepted
    each_field((a, x) -> (a .= taylor_eval.(x, h)), v, series)
    if est !== nothing
        each_field(est, series) do a, x
            @inbounds for i in eachindex(a, x)
                a[i] = _taylor_scaled_term(jet_coefficient(x[i], k.order), h, k.order)
            end
        end
    end
    return v
end
