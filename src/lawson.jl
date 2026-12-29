# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Runge–Kutta methods with the linear part integrated exactly (Lawson 1967). With the nodes c_i, the rows
# a_ij and the weights b_j of a classical method, the stages are
#
#     U_i = exp(c_i hL) u + h Σ_j a_ij exp((c_i − c_j) hL) N(U_j, t + c_j h).
#
# The sums are formed in one of two frames. Without damping, everything is brought back to the start of
# the step, with one exponential forward and one backward for each stage. With damping, the exponentials
# backward would grow without bound, so that the earlier terms travel forward from stage to stage instead,
# which only asks that no stage goes back in time.
#
# Three variants subtract from N, before the change of variables, a part that is then integrated exactly:
# a polynomial in time (`ModifiedLawson`, `GeneralizedLawson`) or a rotation iαu (`OptimizedLawson`).

"""
    ModifiedLawson(method, q)

The modified integrating factor of [Eichwald (2013)](@cite:Eichwald2013), Chapter IV: before the
change of variables, subtract from `N` its Taylor polynomial of degree
`q = 0, 1, 2` at the start of the step, and integrate this polynomial exactly
with the linear part. The thesis takes the derivatives of `N` from a continuous
extension of each Runge–Kutta method. Here they come from the cubic Hermite
interpolant of the previous step, once the linear motion is removed. This serves every
method and adds no evaluation. The first step uses at most a constant. The argument
`method` is one of the Lawson Runge–Kutta methods, whose order is kept.

It helps where waves answer a slower forcing, as in wave packets and viscous
fronts. Three conditions, an addition to the thesis, are checked at every step
for each wave, of linear rate `λ`. First, the step resolves the wave,
`|Im hλ| + Re hλ ⩽ 1`. Second, the wave answers its forcing, `|λu + N| ⩽ |N|`, or
only `Re((λu + N) N̄) ⩽ |N|²` when it is damped by a factor `e` or more in the
step. Third, the forcing is steady: from the second step on, `|hN′| ⩽ |N|` and
`|N′| ⩽ |N′ − λN|`, with `N′` the rate at which `N` changed over the previous
step. Where one of them fails, `method` alone advances the wave. A slope or a
curvature also has to be no larger, over the step, than the term before it.
For a pair with `|bc| > |a−d|²/4` the tests use both fields together, with squared norm
`|c| |x|² + |b| |y|²` in the notation of [`PairLinear`](@ref).

Without these conditions the polynomial would feed the free waves of a sea, and
shorten the steps of a front that a current carries. It needs about twice the
memory of `method`.

# Example

The mode `u′ = −100 u + 1` tends to 1/100. The forcing is constant, so that a
step of any length is exact:

```jldoctest
julia> using WaveTimeSteppers

julia> one!(rate, u, t) = fill!(rate, 1);

julia> forced = SemilinearProblem(one!, DiagonalLinear([-100.0]));

julia> u = [0.0];

julia> evolve!(u, forced, 10.0; step = 5.0,
               method = ModifiedLawson(LawsonRK4(), 0));

julia> u ≈ [1 / 100]
true
```
"""
struct ModifiedLawson{M<:RungeKuttaMethod} <: TimeMethod
    method::M
    degree::Int
    function ModifiedLawson(method::RungeKuttaMethod, degree::Integer)
        method isa ClassicalRK4 && throw(ArgumentError(needs_lawson("ModifiedLawson", method)))
        degree in 0:2 || throw(ArgumentError("the degree of ModifiedLawson is 0, 1 or 2 (got $degree)"))
        return new{typeof(method)}(method, degree)
    end
end

"""
    GeneralizedLawson(method = LawsonDP54(), q = 2)

The generalized integrating factor of [Krogstad (2005)](@cite:Krogstad2005), Eqs. (58) and (59),
extended to steps of unequal lengths: like [`ModifiedLawson`](@ref), with the
polynomial of degree `q = 1, 2` that passes through the present and the `q`
preceding values of `N`, at the true times of the accepted steps. The degree grows from zero over the first steps.

In [Krogstad (2005)](@cite:Krogstad2005), p. 81, these methods are found best suited to damped problems, with rates `λ` near
the negative real axis (p. 81). The three conditions of [`ModifiedLawson`](@ref),
which are an addition to the paper, make them serve other waves as well. For
wave packets, viscous fronts and falling films try `q = 1`. The table in
[`WaveTimeSteppers`](@ref) gives the savings in evaluations. The method needs
about twice the memory of the underlying method. Degree two is not always better.

# Example

The damped mode `u′ = −1000 (u − cos t) − sin t` follows `cos t`, which the
polynomial brings within reach of long steps:

```jldoctest
julia> using WaveTimeSteppers

julia> force!(rate, u, t) = (rate[1] = 1000cos(t) - sin(t));

julia> balance = SemilinearProblem(force!, DiagonalLinear([-1000.0]));

julia> function gap(method)
           u = [1.0]
           evolve!(u, balance, 1.0; method, step = 0.1)
           return abs(u[1] - cos(1))
       end;

julia> gap(LawsonDP54()) > 1, gap(GeneralizedLawson()) < 0.01
(true, true)
```
"""
struct GeneralizedLawson{M<:RungeKuttaMethod} <: TimeMethod
    method::M
    degree::Int
    function GeneralizedLawson(method::RungeKuttaMethod, degree::Integer)
        method isa ClassicalRK4 && throw(ArgumentError(needs_lawson("GeneralizedLawson", method)))
        degree in 1:2 || throw(ArgumentError("the degree of GeneralizedLawson is 1 or 2 (got $degree)"))
        return new{typeof(method)}(method, degree)
    end
end

"""
    OptimizedLawson(method)

An optimized integrating factor that moves the mean nonlinear frequency into the
linear part at each step. Following [Lovisetto et al. (2022)](@cite:Lovisetto2022), Eq. (15),
the shift needs no further evaluation and applies to any `N`. It serves
complex fields such as the envelope of a wave train. At each
step the equation is rewritten, exactly, as

    du/dt = (L + iα) u + (N(u, t) − iα u),    α = Im⟨u, N⟩ / ⟨u, u⟩,

where the real number `α`, the mean nonlinear frequency, makes the remaining
nonlinear term as small as possible at the start of the step. The frequency
is common to all fields and is zero when `u = 0`. The argument `method` is one
of the Lawson Runge–Kutta methods, whose order is kept. The linear part is a
[`DiagonalLinear`](@ref), or there is none.

# Example

The uniform wave `ψ = a exp(i|a|²t)` of `i ψ_t + |ψ|² ψ = 0` is exact for every
step, since `α` is its frequency `|a|²`:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> uniform = SemilinearProblem(cubic!);

julia> ψ = [2.0 + 0.0im];

julia> evolve!(ψ, uniform, 10.0; step = 5.0,
               method = OptimizedLawson(LawsonRK4()));

julia> ψ ≈ [2exp(40im)]
true
```
"""
struct OptimizedLawson{M<:RungeKuttaMethod} <: TimeMethod
    method::M
    function OptimizedLawson(method::RungeKuttaMethod)
        method isa ClassicalRK4 && throw(ArgumentError(needs_lawson("OptimizedLawson", method)))
        return new{typeof(method)}(method)
    end
end

const LawsonMethod = Union{RungeKuttaMethod,ModifiedLawson,GeneralizedLawson,OptimizedLawson}

ModifiedLawson(method::RungeKuttaMethod, degree) = throw(ArgumentError("the degree must be the integer 0, 1 or 2 (got $(repr(degree)))"))
GeneralizedLawson(method::RungeKuttaMethod, degree) = throw(ArgumentError("the degree must be the integer 1 or 2 (got $(repr(degree)))"))
ModifiedLawson(method, degree) = throw(ArgumentError(needs_lawson("ModifiedLawson", method)))
GeneralizedLawson(method, degree) = throw(ArgumentError(needs_lawson("GeneralizedLawson", method)))
GeneralizedLawson(method = LawsonDP54()) = GeneralizedLawson(method, 2)
OptimizedLawson(method) = throw(ArgumentError(needs_lawson("OptimizedLawson", method)))
needs_lawson(name, method) = "$name takes a Lawson Runge–Kutta method such as LawsonDP54() or LawsonRK4() (got $method)"

# The polynomial p₀ + s p₁ + s² p₂/2 subtracted from N over a step, with what is kept of the past.
mutable struct ForcePolynomial{T,S,F,R,B,K,W}
    const degree::Int
    const hermite::Bool
    const coefficients::NTuple{3,S}        # p₀, p₁, p₂
    const previous::S
    const older::S
    const nodes::Vector{T}                 # the distinct nodes c
    const which::Vector{Int}               # the node of stage i, and of the end of the step
    const functions::Matrix{F}             # φ_j(c hL) for j = 1, ..., degree + 1 and each node
    const work::B
    const rotation::R
    const kinds::K                         # of each wave, for the steps of length h: see `wave_kind`
    const weights::W                       # of the two fields in the energy of a pair, see `energy_weights`
    step::T                                # lengths of the last two accepted steps, zero when unknown
    older_step::T
    used::Int                              # the degree in the last trial from the current state
    accepted::Bool                         # whether that trial was: its polynomial then serves inside the step
end

mutable struct LawsonStages{T,S,F,X,P,G}
    const table::RungeKuttaTable{T}
    const exact::Bool                      # false for the classical method on the whole right-hand side
    const moving::Bool                     # the frame that travels with the stages
    const growth::Tuple{T,T}
    const rates::Vector{S}
    const stage::S
    const base::S
    const first::S                         # N at the start of the step, when `known`
    const last::S                          # N at its end, for a method that gives it
    const scratch::X
    const exponents::Vector{T}             # the distinct multiples of h, with their exponentials
    const exponentials::Vector{F}
    const which::Vector{Int}               # the exponential that leads to stage i, zero for none
    const last_use::Vector{Int}
    const needed::Vector{Bool}             # false for a stage that serves the error estimate alone
    const polynomial::P
    const optimized::G
    known::Bool
    h::T
end

base_method(m::RungeKuttaMethod) = m
base_method(m::Union{ModifiedLawson,GeneralizedLawson,OptimizedLawson}) = m.method

function make_kernel(method::LawsonMethod, L::LinearPart, u)
    T = real_type(u)
    tab = table(T, base_method(method))
    n = length(tab.c)
    exact = !(method isa ClassicalRK4)
    growth = growth_bounds(L, T)
    moving = exact && !is_rotation(L, growth)
    # The multiples of h that lead to stage i, and to the end of the step in place n + 1.
    leads = moving ? [zero(T); diff(tab.c); one(T) - tab.c[n]] : [tab.c; one(T)]
    exponents, which = distinct(exact ? leads : zero(leads))
    last_use = [something(findlast(i -> j < i && !iszero(tab.rows[i][j]), 1:n), 0) for j in 1:n]
    for j in 1:n
        needed = !iszero(tab.b[j]) || !(isempty(tab.defect) || iszero(tab.defect[j]))
        needed && (last_use[j] = n + 1)
    end
    needed = Bool[!iszero(b) for b in tab.b]
    tab.fsal && (needed[n] = true)
    for i in n:-1:2, j in 1:i-1
        needed[i] && !iszero(tab.rows[i][j]) && (needed[j] = true)
    end
    return LawsonStages(tab, exact, moving, growth, [new_state(u) for _ in 1:n], new_state(u), new_state(u),
        new_state(u), new_state(u), scratch_field(L, u), exponents, [allocate(L, u, one(c)) for c in exponents],
        which, last_use, needed, make_polynomial(method, tab, L, u), make_optimized(method, L, u), false, T(NaN))
end

function distinct(values::Vector{T}) where {T}
    kept, which = T[], zeros(Int, length(values))
    for (i, x) in pairs(values)
        abs(x) <= 4eps(T) && continue
        k = findfirst(y -> abs(x - y) <= 4eps(T), kept)
        which[i] = k === nothing ? length(push!(kept, x)) : k
    end
    return kept, which
end

make_polynomial(method, tab, L, u) = nothing
# Without a linear part nothing is gained from a polynomial.
make_polynomial(method::Union{ModifiedLawson,GeneralizedLawson}, tab, L::DiagonalLinear{<:Tuple{Vararg{Nothing}}}, u) = nothing
function make_polynomial(method::Union{ModifiedLawson,GeneralizedLawson}, tab, L, u)
    T = real_type(u)
    nodes, which = distinct([tab.c; one(T)])
    functions = [allocate(L, u, inv(oftype(c, factorial(j)))) for j in 1:method.degree+1, c in nodes]
    return ForcePolynomial(method.degree, method isa ModifiedLawson, ntuple(_ -> new_state(u), 3),
                           new_state(u), new_state(u), nodes, which, functions, phi_storage(first(functions)), Rotation(L, u),
                           wave_kinds(L, u), energy_weights(L, u), zero(T), zero(T), 0, false)
end

make_optimized(method, L, u) = nothing
function make_optimized(::OptimizedLawson, L, u)
    L isa DiagonalLinear && all(x -> eltype(x) <: Complex, components(u)) || throw(ArgumentError(
        "OptimizedLawson serves complex fields whose linear part is a DiagonalLinear (got a $(nameof(typeof(L))) and fields of " *
        join(map(x -> string(eltype(x)), components(u)), " and ") * "); choose LawsonDP54() or ModifiedLawson"))
    return true
end

method_order(k::LawsonStages) = k.table.order
error_order(k::LawsonStages) = isempty(k.table.defect) ? 0 : k.table.error_order

decays(growth, h) = h > 0 ? growth[1] < 0 : growth[2] > 0

function prepare!(k::LawsonStages, L, h)
    h == k.h && return k
    k.exact && runs_backwards(k.table) && decays(k.growth, h) && throw(ArgumentError(
        "this method has stages that go back in time, which would multiply the damped modes by growing exponentials; " *
        "with damping choose LawsonBS32, LawsonRK4, LawsonRK43, LawsonDP54, LawsonTsit54, LawsonVerner(6) or an exponential method such as ETDRK4"))
    if k.polynomial === nothing || k.moving
        for (c, E) in zip(k.exponents, k.exponentials)
            evaluate!(E, L, h, Exponential(c))
        end
    end
    prepare_polynomial!(k.polynomial, k, L, h)
    k.h = h
    return k
end

prepare_polynomial!(::Nothing, k, L, h) = nothing
function prepare_polynomial!(p::ForcePolynomial, k, L, h)
    classify!(p.kinds, L, h)
    for (i, c) in pairs(p.nodes)
        prepare_phi!(p.work, L, h, c)
        k.moving || collect_phi!(k.exponentials[i], p.work, 0, one(h), true)
        for j in axes(p.functions, 1)
            collect_phi!(p.functions[j, i], p.work, j, one(h), true)
        end
    end
    return nothing
end

# One trial step of length h from the state u, between the two times t. The result goes to `out` and the error
# estimate to `err`, unless `err` is `nothing`. Nothing that belongs to the accepted past changes. With
# `keep = false` the step starts elsewhere than at the current state, as for output inside a past step.
function trial!(out, err, k::LawsonStages, p::SemilinearProblem, u, t, h, keep::Bool)
    prepare!(k, p.linear, h)
    tab, rates, n = k.table, k.rates, length(k.rates)
    start_rate!(k, p, u, t.first, keep)
    α = nonlinear_frequency(k.optimized, u, rates[1])
    subtract_rotation!(rates[1], α, u)
    q = set_polynomial!(k.polynomial, k, p.linear, u, rates[1], h, keep)
    subtract_polynomial!(rates[1], k.polynomial, min(q, 0), zero(h))
    base = k.moving ? copy_state!(k.base, u) : u
    for i in 2:n
        s = tab.c[i] * h
        k.moving && carry!(k, base, i, α, h, err !== nothing)
        err !== nothing || k.needed[i] || continue
        combine!(k.stage, base, h, tab.rows[i], rates)
        k.moving || turn!(k.stage, k, i, α, s)
        add_polynomial!(k.stage, k.polynomial, q, i, s)
        evaluate_rate!(rates[i], k, p, k.stage, stage_time(t, tab.c[i], h))
        tab.fsal && i == n && copy_state!(k.last, rates[i])
        subtract_rotation!(rates[i], α, k.stage)
        subtract_polynomial!(rates[i], k.polynomial, q, s)
        k.moving || turn_back!(rates[i], k, i, α, s)
    end
    if tab.fsal
        copy_state!(out, k.stage)
    else
        k.moving && carry!(k, base, n + 1, α, h, err !== nothing)
        combine!(out, base, h, tab.b, rates)
        k.moving || turn!(out, k, n + 1, α, h)
        add_polynomial!(out, k.polynomial, q, n + 1, h)
    end
    if err !== nothing
        combine!(err, nothing, h, tab.defect, rates)
        k.moving || turn!(err, k, n + 1, α, h)
    end
    return out
end

# N(u, t) at the start of a step, evaluated once even when the step is tried again.
function start_rate!(k, p, u, t, keep::Bool)
    rate = k.rates[1]
    if keep && k.known
        copy_state!(rate, k.first)
    else
        evaluate_rate!(rate, k, p, u, t)
        if keep
            copy_state!(k.first, rate)
            k.known = true
        end
    end
    return rate
end

function evaluate_rate!(rate, k::LawsonStages, p, u, t)
    p.nonlinear!(rate, u, t)
    k.exact || add_linear!(rate, true, p.linear, u)
    return rate
end

# out ← base + h Σ_j weights_j rates_j
function combine!(out, base, h, weights, rates)
    base === nothing ? zero_state!(out) : copy_state!(out, base)
    for (w, rate) in zip(weights, rates)
        iszero(w) || add_state!(out, h * w, rate)
    end
    return out
end

phase(::Nothing, s) = nothing
phase(α, s) = cis(α * s)

function turn!(u, k, i, α, s)
    e = k.which[i]
    return e == 0 ? u : multiply!(u, k.exponentials[e], k.scratch, phase(α, s))
end
function turn_back!(u, k, i, α, s)
    e = k.which[i]
    return e == 0 ? u : divide!(u, k.exponentials[e], k.scratch, phase(α, s))
end

# In the moving frame, bring the start of the step and the terms still needed to the time of stage i.
function carry!(k, base, i, α, h, estimate)
    e = k.which[i]
    e == 0 && return nothing
    s = phase(α, k.exponents[e] * h)
    multiply!(base, k.exponentials[e], k.scratch, s)
    for j in 1:min(i - 1, length(k.rates))
        k.last_use[j] >= i && (estimate || k.needed[j]) && multiply!(k.rates[j], k.exponentials[e], k.scratch, s)
    end
    return nothing
end

# The mean nonlinear frequency α of the optimized integrating factor ------------------------------------

nonlinear_frequency(::Nothing, u, rate) = nothing
function nonlinear_frequency(::Bool, u, rate)
    fields, rates = components(u), components(rate)
    square = sum(map(x -> sum(abs2, x), fields))
    overlap = sum(map((x, r) -> imag(dot(x, r)), fields, rates))
    return iszero(square) ? zero(overlap) : overlap / square
end

subtract_rotation!(rate, ::Nothing, u) = rate
subtract_rotation!(rate, α, u) = add_state!(rate, complex(zero(α), -α), u)

# The polynomial of the modified and generalized integrating factors ------------------------------------

set_polynomial!(::Nothing, k, L, u, rate, h, keep) = -1
# Choose the polynomial of each wave for a step of length h from u, where N(u, t) is `rate`, and return its degree. It
# serves a wave when the step resolves the wave, the wave answers its forcing, and the forcing is steady.
function set_polynomial!(p::ForcePolynomial, k, L, u, rate, h, keep)
    if !keep                               # a shorter step from the start of the last one keeps its polynomial
        p.accepted || throw(ArgumentError("a later step has failed, and the state inside the last good one is no longer known"))
        return p.used
    end
    p.accepted = false
    value, slope, curvature = p.coefficients
    known = !iszero(p.step)
    copy_state!(value, rate)
    q = !known ? 0 : p.hermite ? hermite_slopes!(p, k, L) : divided_slopes!(p)
    change = add_linear!(copy_state!(k.stage, rate), true, L, u)                    # u′ = L u + N
    keep!(answers, value, p, k.scratch, change, rate)
    if known
        H = p.step
        turn = add_linear!(zero_state!(k.stage), true, L, rate)                     # L N
        keep!((_, n, before, turn) -> steady(h, H, n, before, turn), value, p, k.scratch, rate, p.previous, turn)
        # Over the step, each further term is no larger than the term before it.
        lower(_, x, n) = no_larger(times(h, x), n)
        q >= 1 && keep!(lower, slope, p, k.scratch, slope, value)
        q == 2 && keep!(lower, curvature, p, k.scratch, curvature, slope)
    end
    return p.used = q
end

# The kind of a wave of rate λ in steps of length h, from z = hλ. A step does not resolve (0) an undamped wave that
# turns by more than one radian: the quadrature of the method does not follow the rotation, and the difference between its
# integral of the polynomial and the exact one, taken with the exponential of the wave, would feed this wave at each
# step. The free part of a wave damped by a factor e or more dies within the step (2). The other waves are of kind 1.
wave_kind(z) = abs(imag(z)) + real(z) > 1 ? Int8(0) : real(z) <= -1 ? Int8(2) : Int8(1)
@inline function wave_kind(h, a, b, c, d)
    mean, half = h * ((a + d) / 2), h * sqrt(complex((a - d) * (a - d) / 4 + b * c))
    return min(wave_kind(mean + half), wave_kind(mean - half))
end
wave_kinds(L::DiagonalLinear, u) = map(λ -> λ === nothing ? nothing : similar(λ, Int8), L.rates)
wave_kinds(::PairLinear, u) = similar(first(components(u)), Int8)
classify!(kinds, L::DiagonalLinear, h) =
    (map((K, λ) -> (K === nothing || (K .= wave_kind.(h .* λ)); nothing), kinds, L.rates); nothing)
classify!(kinds, L::PairLinear, h) = (kinds .= wave_kind.(h, L.a, L.b, L.c, L.d); nothing)

# A wave answers its forcing when |r| ⩽ |N|, where r = L u + N is its rate of change: it lies nearer to the forced state
# than rest does. In a free wave the forcing turns with the wave, and the plain method, which works in the frame of the
# wave, is the more accurate. The present state says less of a wave whose free part dies within the step. There L u
# and N have to oppose each other, ⟨r, N⟩ ⩽ |N|². They do not when N itself damps the wave, which the polynomial would
# then make grow.
@inline function answers(kind, r, n)
    kind == 0 && return false
    m = extent(n)
    r, n = over(r, m), over(n, m)
    return (kind == 1 ? product(r, r) : product(r, n)) <= product(n, n)
end

# A forcing is steady when it changes over the step by no more than its size, |hN′| ⩽ |N|, since the past says nothing
# useful about a faster change, and when it changes no faster than in the frame of the wave, |N′| ⩽ |N′ − L N|. Here N′
# is the last change of N, over the step H.
@inline function steady(h, H, n, before, turn)
    slope = over(minus(n, before), H)
    return no_larger(times(h, slope), n) && no_larger(slope, minus(slope, turn))
end

# The measures of one wave: a number, or the two fields of a pair with their weights. The comparisons are scaled, so
# that no square overflows or vanishes, and are false for n = 0.
@inline no_larger(x, n) = (m = extent(n); x = over(x, m); n = over(n, m); product(x, x) <= product(n, n))
@inline extent(x::Number) = max(abs(real(x)), abs(imag(x)))
@inline extent(x::Tuple) = max(extent(x[1]), extent(x[2]))
@inline product(x::Number, y::Number) = real(x * conj(y))
@inline product(x::Tuple, y::Tuple) = product(x[1], y[1]) + product(x[2], y[2])
@inline over(x::Number, m) = x / m
@inline over(x::Tuple, m) = (x[1] / m, x[2] / m)
@inline minus(x::Number, y::Number) = x - y
@inline minus(x::Tuple, y::Tuple) = (x[1] - y[1], x[2] - y[2])
@inline times(a, x::Number) = a * x
@inline times(a, x::Tuple) = (a * x[1], a * x[2])

# Keep v in the waves where the condition holds for the given states, and set it to zero elsewhere, also in the fields
# without a linear part, where the polynomial changes nothing for the better.
keep!(holds::F, v, p, scratch, states::Vararg{Any,N}) where {F,N} = keep_waves!(holds, v, p.kinds, p.weights, scratch, states...)
function keep_waves!(holds::F, v, kinds, ::Nothing, scratch, states::Vararg{Any,N}) where {F,N}
    map((x, K, fields...) -> (keep_where!(holds, x, K, fields...); nothing), components(v), kinds, map(components, states)...)
    return nothing
end
keep_where!(holds, x, ::Nothing, fields...) = fill!(x, zero(eltype(x)))
keep_where!(holds::F, x, K, fields::Vararg{Any,N}) where {F,N} = (x .= ifelse.(holds.(K, fields...), x, zero(eltype(x))))
function keep_waves!(holds::F, v, kinds, weights, scratch, states::Vararg{Any,N}) where {F,N}
    x, y = components(v)
    waves(speaking) = map(s -> Broadcast.broadcasted(speaking, weights, components(s)[1], components(s)[2]), states)
    scratch .= holds.(kinds, waves(for_second)...)
    x .= ifelse.(holds.(kinds, waves(for_first)...), x, zero(eltype(x)))
    y .= ifelse.(iszero.(scratch), zero(eltype(y)), y)
    map(z -> (fill!(z, zero(eltype(z))); nothing), other_fields(v))
    return nothing
end

# In an oscillation each field of a pair vanishes in turn, and the energy |c| x² + |b| y² of the wave speaks for both.
# Otherwise each field speaks for itself. The weights are the roots of the coefficients, for x and then for y.
energy_weights(::DiagonalLinear, u) = nothing
function energy_weights(L::PairLinear, u)
    x = first(components(u))
    weights = similar(x, NTuple{4,real(eltype(x))})
    weights .= pair_weights.(L.a, L.b, L.c, L.d)
    return weights
end
@inline function pair_weights(a, b, c, d)
    β, γ = sqrt(abs(b)), sqrt(abs(c))
    one, none, top = oneunit(β), zero(β), max(β, γ)
    return abs(b * c) > abs2(a - d) / 4 ? (γ / top, β / top, γ / top, β / top) : (one, none, none, one)
end
@inline for_first(w, x, y) = (w[1] * x, w[2] * y)
@inline for_second(w, x, y) = (w[3] * x, w[4] * y)

# With v(s) = exp((H − s)L) u(t − H + s) over the previous step of length H, the cubic Hermite interpolant
# of v gives its derivatives at the end from A = v′(0) = exp(HL) N(t − H), from the mean slope
# B = (v(H) − v(0))/H, kept in `older`, and from C = v′(H) = N. Then N′ = v″ + L N and N″ = v‴ + 2L v″ + L² N.
function hermite_slopes!(p, k, L)
    p.degree == 0 && return 0
    value, slope, curvature = p.coefficients
    B, C, H = p.older, value, p.step
    A = rotate!(copy_state!(k.stage, p.previous), p.rotation, L, H)
    each_field((x, a, b, c) -> (x .= (2 .* (a .- b) .+ 4 .* (c .- b)) ./ H), slope, A, B, C)
    if p.degree == 2
        each_field((y, a, b, c) -> (y .= 6 .* ((a .- b) .+ (c .- b)) ./ H^2), curvature, A, B, C)
        w = k.stage
        each_field((y, x) -> (y .= 2 .* x), w, slope)
        add_linear!(curvature, true, L, add_linear!(w, true, L, C))
    end
    add_linear!(slope, true, L, C)
    return p.degree
end

# Newton's interpolation at the times 0, −H and −H − J of the present and the two preceding values.
function divided_slopes!(p)
    value, slope, curvature = p.coefficients
    H, J = p.step, p.older_step
    each_field((x, c, b) -> (x .= (c .- b) ./ H), slope, value, p.previous)
    (p.degree == 1 || iszero(J)) && return 1
    each_field((y, x, b, a) -> (y .= 2 .* (x .- (b .- a) ./ J) ./ (H + J)), curvature, slope, p.previous, p.older)
    add_state!(slope, H / 2, curvature)
    return 2
end

# u ← u + Σ_j s^(j+1) φ_{j+1}(sL) p_j, the integral of the polynomial over the time s that leads to stage i
add_polynomial!(u, ::Nothing, q, i, s) = u
function add_polynomial!(u, p::ForcePolynomial, q, i, s)
    node = p.which[i]
    node == 0 && return u
    weight = s
    for j in 0:q
        add_product!(u, weight, p.functions[j+1, node], p.coefficients[j+1])
        weight *= s
    end
    return u
end

# rate ← rate − P(s)
subtract_polynomial!(rate, ::Nothing, q, s) = rate
function subtract_polynomial!(rate, p::ForcePolynomial, q, s)
    value, slope, curvature = p.coefficients
    if q == 0
        each_field((r, a) -> (r .-= a), rate, value)
    elseif q == 1
        each_field((r, a, b) -> (r .-= a .+ s .* b), rate, value, slope)
    else
        half = s^2 / 2
        each_field((r, a, b, c) -> (r .-= a .+ s .* b .+ half .* c), rate, value, slope, curvature)
    end
    return rate
end

# After an accepted step of length H from u to v. The step may differ from h under energy relaxation.
function accept!(k::LawsonStages, L, u, v, H, reusable::Bool)
    keep_history!(k.polynomial, k, L, u, v, H)
    k.known = k.table.fsal && reusable
    k.known && copy_state!(k.first, k.last)
    return nothing
end

keep_history!(::Nothing, k, L, u, v, H) = nothing
function keep_history!(p::ForcePolynomial, k, L, u, v, H)
    if p.degree > 0 && p.hermite
        rotate!(copy_state!(p.older, u), p.rotation, L, H)
        each_field((b, y) -> (b .= (y .- b) ./ H), p.older, v)
    elseif p.degree == 2
        # After a change of direction the older value might lie at the present time.
        p.older_step = H * p.step > 0 ? p.step : zero(H)
        iszero(p.older_step) || copy_state!(p.older, p.previous)
    end
    copy_state!(p.previous, k.first)
    p.step, p.accepted = H, true
    return nothing
end

# Forget the past, when the state no longer continues it.
function forget!(k::LawsonStages)
    k.known = false
    forget_polynomial!(k.polynomial)
    return nothing
end
forget_polynomial!(::Nothing) = nothing
forget_polynomial!(p::ForcePolynomial) = (p.step = p.older_step = zero(p.step); nothing)
