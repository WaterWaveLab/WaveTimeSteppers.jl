# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    IMEXMethod <: TimeMethod

Advance `u′ = L u + N(u, t)` with constant `L` implicit and the
remainder explicit. Supply a fixed step consistent with the stability
limit of the explicit part. A matrix or operator must support solves
with `I − α L`. See [Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997),
Section 2, and [Ascher, Ruuth and Wetton (1995)](@cite:Ascher1995),
Section 3.

```jldoctest
using WaveTimeSteppers
IMEXSBDF(3) isa IMEXMethod

# output
true
```
"""
abstract type IMEXMethod <: TimeMethod end

"""
    IMEXEuler()

Combine forward Euler for `N` and backward Euler for `L`. The first-order
ARS(1,1,1) step solves `(I − h L) v = u + h N(u, t)` and damps very
stiff linear modes. See [Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997),
Section 2.1, pp. 155–156.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, 1), DiagonalLinear(-3))
u = [1.0]
step!(u, TimeStepper(p, u; method = IMEXEuler()), 1)
only(u)

# output
0.5
```
"""
struct IMEXEuler <: IMEXMethod end

"""
    IMEXARS222()

Take the stiffly accurate second-order ARS(2,2,2) step. Two explicit
evaluations and two solves share the linear shift `γ h`, with
`γ = 1 − √2/2`. The implicit part is L-stable. See
[Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997), Section 2.6, p. 158.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, 2), DiagonalLinear(-2))
u = [1.0]
step!(u, TimeStepper(p, u; method = IMEXARS222()), 0.5)
only(u) ≈ 1

# output
true
```
"""
struct IMEXARS222 <: IMEXMethod end

"""
    IMEXARS232()

Use the second-order ARS(2,3,2) pair with two L-stable implicit stages
and three explicit evaluations. Its explicit stability polynomial agrees
with the exponential through degree three. See
[Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997), Section 2.5, pp. 157–158.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, t))
u = [0.0]
step!(u, TimeStepper(p, u; method = IMEXARS232()), 1)
only(u) ≈ 0.5

# output
true
```
"""
struct IMEXARS232 <: IMEXMethod end

"""
    IMEXARS233()

Use the third-order ARS(2,3,3) pair with two A-stable implicit stages
and three explicit evaluations. The implicit stability function tends
to `1 − √3` at infinity. For dispersive waves the explicit part still
restricts the step. See [Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997),
Section 2.4, p. 157, and [Hunter, Sun and Xing (2024)](@cite:Hunter2024),
Sections 2.3–2.4.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(im))
u = ComplexF64[1]
step!(u, TimeStepper(p, u; method = IMEXARS233()), 0.1)
abs(only(u) - cis(0.1)) < 1e-4

# output
true
```
"""
struct IMEXARS233 <: IMEXMethod end

"""
    IMEXARS343()

Use the third-order ARS(3,4,3) pair with three L-stable implicit stages
and four explicit evaluations. The diagonal is the middle root of
`6γ³ − 18γ² + 9γ − 1 = 0`. The equal last two explicit stage coefficients
give the fourth-degree Taylor stability polynomial for the explicit part.
See [Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997), Section 2.7,
pp. 158–159.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(-1000))
u = [1.0]
step!(u, TimeStepper(p, u; method = IMEXARS343()), 1)
abs(only(u)) < 0.01

# output
true
```
"""
struct IMEXARS343 <: IMEXMethod end

"""
    IMEXARS443()

Take the stiffly accurate, third-order ARS(4,4,3) step. Four explicit
evaluations and four implicit solves give the solution at the last
stage. All coefficients are rational and the implicit part is L-stable.
See [Ascher, Ruuth and Spiteri (1997)](@cite:Ascher1997), Section 2.8,
pp. 159–160.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, t^2))
u = [0.0]
step!(u, TimeStepper(p, u; method = IMEXARS443()), 1)
only(u) ≈ 1/3

# output
true
```
"""
struct IMEXARS443 <: IMEXMethod end

"""
    IMEXCNAB()

Advance `L` by Crank–Nicolson and `N` by two-step Adams–Bashforth.
The second-order formula uses `(3 Nⁿ − Nⁿ⁻¹)/2` and averages `L u` at the
two ends. It provides little damping of very stiff linear modes. A change
of state or step length starts the history again with [`IMEXARS222`](@ref).
Use equal steps without relaxation or noise. See
[Ascher, Ruuth and Wetton (1995)](@cite:Ascher1995), Section 3.2, p. 802.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, t))
u = [0.0]
evolve!(u, p, 1.0; method = IMEXCNAB(), step = 0.125)
only(u) ≈ 0.5

# output
true
```
"""
struct IMEXCNAB <: IMEXMethod end

"""
    IMEXSBDF(order)

Use a semi-implicit backward differentiation formula of order one to
four. Extrapolate `N` from the last `order` states and evaluate `L u`
at the new time. The first order is [`IMEXEuler`](@ref). The remaining
orders start with one [`IMEXARS222`](@ref) step or, for orders three and
four, with `order − 1` steps of [`IMEXARS443`](@ref). A change of state
or step length restarts this sequence. Use equal steps without relaxation
or noise. Orders three and four damp large negative real eigenvalues but
are not A-stable. See [Ascher, Ruuth and Wetton (1995)](@cite:Ascher1995),
Eqs. (13), (17), (24) and (33).

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, 1))
u = [0.0]
evolve!(u, p, 1.0; method = IMEXSBDF(4), step = 0.125)
only(u) ≈ 1

# output
true
```
"""
struct IMEXSBDF <: IMEXMethod
    order::Int
    function IMEXSBDF(order)
        order isa Integer && !(order isa Bool) && 1 <= order <= 4 ||
            throw(ArgumentError("choose an integer IMEXSBDF order from 1 to 4 (got $order)"))
        return new(Int(order))
    end
end

const ARSMethod = Union{IMEXEuler,IMEXARS222,IMEXARS232,IMEXARS233,IMEXARS343,IMEXARS443}
const IMEXMultistep = Union{IMEXCNAB,IMEXSBDF}
needs_rotation(::IMEXMethod) = false
has_error_estimate(::IMEXMethod) = false
allows_relaxation(::IMEXMultistep) = false
allows_noise(::IMEXMultistep) = false
method_order(::IMEXEuler) = 1
method_order(::Union{IMEXARS222,IMEXARS232,IMEXCNAB}) = 2
method_order(::Union{IMEXARS233,IMEXARS343,IMEXARS443}) = 3
method_order(m::IMEXSBDF) = m.order
make_kernel(m::IMEXMethod, p::AbstractTimeProblem, u) = throw(ArgumentError(
    "use $(nameof(typeof(m))) with a SemilinearProblem supplying L and the nonlinear rate"))

# Row i advances to Yᵢ. The columns of A multiply L Y₁, …, L Yᵢ,
# those of E multiply N(u), N(Y₁), …, N(Yᵢ₋₁). The zero implicit
# column at the initial state is omitted. Equal weights, when used,
# are the last row of A except in ARS(2,3,3).
function ars_table(::Type{T}, ::IMEXEuler) where {T}
    return T[1], ones(T, 1, 1), ones(T, 1, 1)
end

function ars_table(::Type{T}, m::Union{IMEXARS222,IMEXARS232}) where {T}
    γ = one(T) - sqrt(T(2))/2
    δ = m isa IMEXARS222 ? 1 - inv(2γ) : -2sqrt(T(2))/3
    return T[γ, 1], T[γ 0; 1-γ γ], T[γ 0; δ 1-δ]
end

function ars_table(::Type{T}, ::IMEXARS233) where {T}
    γ = (3 + sqrt(T(3)))/6
    return T[γ, 1-γ], T[γ 0; 1-2γ γ], T[γ 0; γ-1 2(1-γ)]
end

function ars_table(::Type{T}, ::IMEXARS343) where {T}
    γ = newton_polish(x -> (((6x - 18)*x + 9)*x - 1, (18x - 36)*x + 9), T(4)/9)
    c = (1 + γ)/2
    b₁ = (-6γ^2 + 16γ - 1)/4
    b₂ = (6γ^2 - 20γ + 5)/4
    # The printed table rounds its free coefficients. With x = â₄₂ = â₄₃
    # and y = â₃₂, order three and the explicit z⁴ term require
    # γ (b₂ y + (γ + c) x) = 1/6 and γ² x y = 1/24. Take the positive x.
    x = (1 + sqrt(1 - 6(γ + c)*b₂))/(12γ*(γ + c))
    y = inv(24γ^2*x)
    return T[γ, c, 1], T[γ 0 0; (1-γ)/2 γ 0; b₁ b₂ γ],
           T[γ 0 0; c-y y 0; 1-2x x x]
end

function ars_table(::Type{T}, ::IMEXARS443) where {T}
    return T[1//2, 2//3, 1//2, 1],
           T[1//2 0 0 0; 1//6 1//2 0 0; -1//2 1//2 1//2 0; 3//2 -3//2 1//2 1//2],
           T[1//2 0 0 0; 11//18 1//18 0 0; 5//6 -5//6 1//2 0; 1//4 7//4 3//4 -7//4]
end

mutable struct ARSStages{M,T,S,C}
    const method::M
    const nodes::Vector{T}
    const A::Matrix{T}
    const E::Matrix{T}
    const rates::Vector{S}
    const linear::Vector{S}
    const rhs::S
    const cache::C
    known::Bool
end

function make_kernel(m::ARSMethod, p::SemilinearProblem, u)
    T = real_type(u)
    nodes, A, E = ars_table(T, m)
    n = length(nodes)
    finish = m isa Union{IMEXARS232,IMEXARS233,IMEXARS343}
    rates = [new_state(u) for _ in 1:(n + finish)]
    linear = [new_state(u) for _ in 1:(n - 1 + (m isa IMEXARS233))]
    return ARSStages(m, nodes, A, E, rates, linear, new_state(u), ShiftedCache(T), false)
end

method_order(k::ARSStages) = method_order(k.method)
error_order(::ARSStages) = 0
forget!(k::ARSStages) = (k.known = false; nothing)
accept!(k::ARSStages, L, u, v, H, unchanged) = forget!(k)
probe_problem!(u, s::TimeStepper, ::ARSStages) = check_problem!(u, s)

function start_rate!(k::ARSStages, p, u, t, keep::Bool)
    r = k.rates[1]
    keep && k.known || p.nonlinear!(r, u, t)
    k.known = keep
    return r
end

function trial!(out, err, k::ARSStages, p::SemilinearProblem, u, t::StepTimes, h, keep::Bool)
    start_rate!(k, p, u, t.first, keep)
    n = length(k.nodes)
    α = h * k.A[1, 1]
    # A shorter interpolation trial must not evict the factorization
    # shared by all full steps. Its stages share their own temporary LU.
    cache = !keep && p.linear isa MatrixLinear ? ShiftedCache(typeof(h)) : k.cache
    # Pair N(Yⱼ) + L Yⱼ and L Yⱼ + N(u) before adding u so both stiff
    # equilibria (L u + N(u) = 0) and stiff decay (N = 0) avoid cancellation.
    for i in 1:n
        zero_state!(k.rhs)
        add_state!(k.rhs, α, k.rates[1])
        for j in 1:i-1
            e = k.E[i, j+1]
            a = k.A[i, j] - e
            iszero(e) || each_field((acc, rj, lj) -> (acc .+= (h * e) .* (rj .+ lj)),
                                    k.rhs, k.rates[j+1], k.linear[j])
            iszero(a) || each_field((acc, lj, r1) -> (acc .+= (h * a) .* (lj .+ r1)),
                                    k.rhs, k.linear[j], k.rates[1])
        end
        add_state!(k.rhs, one(h), u)
        solve_shifted!(out, p.linear, α, k.rhs; cache)
        i <= length(k.linear) && apply_linear!(k.linear[i], p.linear, out)
        i < length(k.rates) && p.nonlinear!(k.rates[i+1], out, stage_time(t, k.nodes[i], h))
    end
    if k.method isa IMEXARS233
        zero_state!(k.rhs)
        for j in 1:n
            each_field((acc, rj, lj) -> (acc .+= (h / 2) .* (rj .+ lj)),
                       k.rhs, k.rates[j+1], k.linear[j])
        end
        copy_state!(out, u)
        add_state!(out, one(h), k.rhs)
    elseif k.method isa Union{IMEXARS232,IMEXARS343}
        # The last stage Yₙ already carries the exact L weights. Add only
        # the balanced N differences Σ aⱼ (Nⱼ₊₁ − N₁) so equilibria stay exact.
        zero_state!(k.rhs)
        for j in 1:n
            a = j < n ? k.A[n, j] - k.E[n, j+1] : k.A[n, j]
            iszero(a) && continue
            each_field((acc, rj, r1) -> (acc .+= (h * a) .* (rj .- r1)),
                       k.rhs, k.rates[j+1], k.rates[1])
        end
        add_state!(out, one(h), k.rhs)
    end
    return out
end

# Normalize the coefficient of the new state to one. The entries of a
# multiply old states, b extrapolates N, and σ h is the implicit shift.
imex_weights(::Type{T}, ::IMEXCNAB) where {T} = (T[1], T[3, -1], one(T)/2)
function imex_weights(::Type{T}, m::IMEXSBDF) where {T}
    m.order == 1 && return (T[1], T[1], one(T))
    m.order == 2 && return (T[4, -1]/3, T[2, -1], T(2)/3)
    m.order == 3 && return (T[18, -9, 2]/11, T[3, -3, 1], T(6)/11)
    return (T[48, -36, 16, -3]/25, T[4, -6, 4, -1], T(12)/25)
end

mutable struct IMEXHistory{M,T,S,K,C}
    const method::M
    const a::Vector{T}
    const b::Vector{T}
    const σ::T
    const states::Vector{S}
    const rates::Vector{S}
    const starter::K
    const cache::C
    count::Int
    h::T
end

function make_kernel(m::IMEXMultistep, p::SemilinearProblem, u)
    T = real_type(u)
    a, b, σ = imex_weights(T, m)
    starter = method_order(m) == 1 ? IMEXEuler() : method_order(m) == 2 ? IMEXARS222() : IMEXARS443()
    return IMEXHistory(m, a, b, σ, [new_state(u) for _ in 2:length(a)],
                       [new_state(u) for _ in 2:length(b)], make_kernel(starter, p, u),
                       ShiftedCache(T), 0, zero(T))
end

method_order(k::IMEXHistory) = method_order(k.method)
error_order(::IMEXHistory) = 0
rate_holder(k::IMEXHistory) = k.starter
probe_problem!(u, s::TimeStepper, ::IMEXHistory) = check_problem!(u, s)

function trial!(out, err, k::IMEXHistory, p::SemilinearProblem, u, t::StepTimes, h, keep::Bool)
    # A sample inside the last accepted step starts at its left endpoint.
    # It must neither read history from the right endpoint nor shift it.
    if !keep || (!isempty(k.rates) && (h != k.h || k.count < length(k.rates)))
        return trial!(out, err, k.starter, p, u, t, h, keep)
    end
    r = start_rate!(k.starter, p, u, t.first, true)
    α = k.σ * h
    rhs = k.starter.rhs
    if k.method isa IMEXCNAB
        apply_linear!(out, p.linear, u)
        copy_state!(rhs, u)
        add_state!(rhs, α, out)
    else
        each_field((y, x) -> (y .= k.a[1] .* x), rhs, u)
        for j in eachindex(k.states)
            add_state!(rhs, k.a[j+1], k.states[j])
        end
    end
    add_state!(rhs, α * k.b[1], r)
    for j in eachindex(k.rates)
        add_state!(rhs, α * k.b[j+1], k.rates[j])
    end
    return solve_shifted!(out, p.linear, α, rhs; cache = k.cache)
end

# Only a committed step moves the past. Recycle the oldest buffers.
function push_imex!(past, count, value)
    isempty(past) && return nothing
    slot = past[count]
    for j in count:-1:2
        past[j] = past[j-1]
    end
    past[1] = copy_state!(slot, value)
    return nothing
end

function accept!(k::IMEXHistory, L, u, v, H, unchanged)
    unchanged || return forget!(k)
    k.count = min(H == k.h ? k.count + 1 : 1, length(k.rates))
    k.h = H
    push_imex!(k.rates, k.count, k.starter.rates[1])
    push_imex!(k.states, k.count, u)
    return forget!(k.starter)
end

forget!(k::IMEXHistory) = (k.count = 0; forget!(k.starter))
function memory(k::IMEXHistory)
    return (h = k.h, rates = [duplicate(k.rates[i]) for i in 1:k.count],
            states = [duplicate(k.states[i]) for i in 1:min(k.count, length(k.states))])
end

function remember!(k::IMEXHistory, m::NamedTuple)
    k.h, k.count = m.h, length(m.rates)
    for i in eachindex(m.rates)
        copy_state!(k.rates[i], m.rates[i])
    end
    for i in eachindex(m.states)
        copy_state!(k.states[i], m.states[i])
    end
    return forget!(k.starter)
end
