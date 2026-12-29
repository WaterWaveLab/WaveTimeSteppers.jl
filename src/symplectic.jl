# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export PartitionedProblem, SplitProblem, SymplecticMethod, SymplecticEuler, StormerVerlet
export Yoshida4, Yoshida6, BlanesMoan4, BlanesMoan6, SymmetricComposition, GaussLegendreRK

"""
    PartitionedProblem(dq!, dp!; energy = nothing, model = nothing)

Describe a pair of equations for position and momentum. The callbacks
`dq!(out, q, p, t)` and `dp!(out, q, p, t)` fill the respective rates without
changing either input. Supply the state in that order as a tuple or named
tuple. Each part can itself be a tuple or named tuple of arrays.

For a separable Hamiltonian `H = T(p) + V(q)`, the velocity depends only
on momentum and the force only on position. The default [`StormerVerlet`](@ref)
and the other explicit splittings require this independence. Both rates
may also depend on time. Use [`GaussLegendreRK`](@ref) for a general
Hamiltonian, including mixed position and momentum terms. See
[Hairer, Lubich and Wanner (2006)](@cite:Hairer2002), pp. 3–8 and 191–192.

Supply `energy(u)` to measure an invariant and `model` to identify a run
on restart. Each rate call counts as one evaluation.

```jldoctest
julia> using WaveTimeSteppers

julia> pendulum = PartitionedProblem((v,q,p,t) -> copyto!(v,p), (f,q,p,t) -> (f .= .-sin.(q)));

julia> u = (q = [0.8], p = [0.0]);

julia> run = evolve!(u, pendulum, 0.1; step = 0.01);

julia> u.q[1] < 0.8 && u.p[1] < 0 && run.evaluations == 30
true
```
"""
struct PartitionedProblem{Q,P,E,M} <: AbstractTimeProblem
    dq!::Q
    dp!::P
    energy::E
    model::M
    evaluations::Base.RefValue{Int}
end

function PartitionedProblem(dq!, dp!; energy = nothing, model = nothing)
    (dq! === nothing || dp! === nothing) && throw(ArgumentError(
        "PartitionedProblem needs two rate functions, each taking (out, q, p, t)"))
    return PartitionedProblem(dq!, dp!, energy, model, Ref(0))
end

# Expose flat arrays to the state algebra but keep the two groups for the rates.
const _FieldGroup = Union{Tuple,NamedTuple}
const _GroupedPair = Union{Tuple{_FieldGroup,Union{AbstractArray,_FieldGroup}},
                           Tuple{AbstractArray,_FieldGroup}}
const _GroupedState = Union{_GroupedPair,NamedTuple{names,<:_GroupedPair} where names}
components(u::_GroupedState) = (components(u[1])..., components(u[2])...)
new_state(u::_GroupedState) = map(new_state, u)
same_grid(u::_GroupedState, v::_GroupedState) =
    same_names(u, v) && same_grid(u[1], v[1]) && same_grid(u[2], v[2])

function adapt_problem(p::PartitionedProblem, u)
    u isa _FieldGroup && length(u) == 2 && all(x -> !isempty(components(x)), u) ||
        throw(ArgumentError("PartitionedProblem needs two nonempty parts, for example (q = [1.0], p = [0.0])"))
    return PartitionedProblem(p.dq!, p.dp!; p.energy, p.model)
end

"""
    SplitProblem(flows...; energy = nothing, model = nothing)

Split an evolution equation into at least two parts. Each `flow!(u, t, h)`
advances its part in place by the signed duration `h`. The first flow
advances the clock from `t` to `t + h`. All other flows see time frozen at
the supplied `t`, as in the extended system of
[McLachlan and Quispel (2002)](@cite:McLachlan2002), pp. 348–349.
Autonomous flows ignore `t`.

The default [`StormerVerlet`](@ref) sweeps forward and back. The stated
orders assume exact subflows. Approximate flows can reduce the order,
break reversibility or destroy symplecticity. Higher orders can require
backward substeps, unsuitable for irreversible diffusion. Each flow call
counts once. Optional `energy(u)` and `model` describe an invariant and
the identity of the equation at restart.

```jldoctest
julia> using WaveTimeSteppers

julia> kick!(u,t,h) = (u[2] -= h*u[1]);

julia> drift!(u,t,h) = (u[1] += h*u[2]);

julia> u = [1.0, 0.0];

julia> step!(u, TimeStepper(SplitProblem(kick!, drift!), u), 0.5) == [0.875, -0.46875]
true
```
"""
struct SplitProblem{F,E,M} <: AbstractTimeProblem
    flows::F
    energy::E
    model::M
    evaluations::Base.RefValue{Int}
    function SplitProblem(flows...; energy = nothing, model = nothing)
        length(flows) >= 2 && !any(isnothing, flows) || throw(ArgumentError(
            "SplitProblem needs at least two flows, each taking (u, t, h)"))
        return new{typeof(flows),typeof(energy),typeof(model)}(flows, energy, model, Ref(0))
    end
end
adapt_problem(p::SplitProblem, u) = SplitProblem(p.flows...; p.energy, p.model)
const _SplitOrPair = Union{PartitionedProblem,SplitProblem}
problem_linear(::_SplitOrPair) = DiagonalLinear()
problem_energy(p::_SplitOrPair) = p.energy
problem_model(p::_SplitOrPair) = p.model
problem_evaluations(p::_SplitOrPair) = p.evaluations[]
default_method(::_SplitOrPair) = StormerVerlet()
Base.show(io::IO, ::PartitionedProblem) = print(io, "PartitionedProblem for (q, p)")
Base.show(io::IO, p::SplitProblem) = print(io, "SplitProblem with ", length(p.flows), " flows")

"""
    SymplecticMethod <: TimeMethod

A family of fixed-step methods for Hamiltonian evolution. The defining
property of a symplectic step is preservation of the canonical two-form.
This allows energy to oscillate. For analytic Hamiltonians and trajectories
in a compact set, backward error analysis explains long-time near-conservation
at sufficiently small constant steps. See [Hairer, Lubich and Wanner (2006)](@cite:Hairer2002),
Theorems IX.3.1 and IX.8.1. The assumptions on the equation and subflows
are specific to each method.

```jldoctest
julia> using WaveTimeSteppers

julia> StormerVerlet() isa SymplecticMethod && !has_error_estimate(Yoshida4())
true
```
"""
abstract type SymplecticMethod <: TimeMethod end
abstract type _SplittingMethod <: SymplecticMethod end
needs_rotation(::SymplecticMethod) = false
allows_noise(::SymplecticMethod) = false
allows_relaxation(::SymplecticMethod) = false
has_error_estimate(::SymplecticMethod) = false

# These one-step kernels keep no accepted history. Interpolation can reuse all
# working arrays. The default memory and remember! methods suffice on restart.
abstract type _GeometricStages end
error_order(::_GeometricStages) = 0
forget!(::_GeometricStages) = nothing
accept!(::_GeometricStages, L, u, v, h, reusable) = nothing

"""
    SymplecticEuler(; order = :qp)

Advance position first and momentum second for `:qp`, or reverse the order
for `:pq`. Each update uses the most recent value of the other variable.
The two first-order maps are adjoints on separable systems
([Hairer, Lubich and Wanner (2006)](@cite:Hairer2002), pp. 4, 149).
For a [`SplitProblem`](@ref) these choices apply all the flows in the
given or reverse order, respectively.

```jldoctest
julia> using WaveTimeSteppers

julia> p = PartitionedProblem((v,q,p,t) -> copyto!(v,p), (f,q,p,t) -> (f .= .-q));

julia> u = ([1.0], [0.0]);

julia> step!(u, TimeStepper(p, u; method = SymplecticEuler(order = :pq)), 0.5) == ([0.75], [-0.5])
true
```
"""
struct SymplecticEuler <: _SplittingMethod
    order::Symbol
    function SymplecticEuler(; order = :qp)
        order in (:qp, :pq) || throw(ArgumentError("choose order = :qp or :pq for SymplecticEuler"))
        return new(order)
    end
end
method_order(::SymplecticEuler) = 1
Base.show(io::IO, m::SymplecticEuler) = print(io, "SymplecticEuler(order = :", m.order, ")")

"""
    StormerVerlet(; variant = :velocity)

Use two half kicks around a full drift for `:velocity`, or two half
drifts around a full kick for `:position`. These second-order symmetric
steps apply to separable systems. See [Hairer, Lubich and Wanner (2003)](@cite:Hairer2003),
p. 401, equations (1.5) and (1.6). For a [`SplitProblem`](@ref) the
default Strang sweep takes a half step of each flow up to the last, a
full last step and the same half steps in reverse. The position variant
reverses the list before the sweep. See [McLachlan and Quispel (2002)](@cite:McLachlan2002),
equation (1.4).

```jldoctest
julia> using WaveTimeSteppers

julia> p = PartitionedProblem((v,q,p,t) -> copyto!(v,p), (f,q,p,t) -> (f .= .-q));

julia> u = ([1.0], [0.0]);

julia> s = TimeStepper(p, u; method = StormerVerlet(variant = :position));

julia> step!(u, s, 0.5) == ([0.875], [-0.5])
true
```
"""
struct StormerVerlet <: _SplittingMethod
    variant::Symbol
    function StormerVerlet(; variant = :velocity)
        variant in (:velocity, :position) || throw(ArgumentError(
            "choose variant = :velocity or :position for StormerVerlet"))
        return new(variant)
    end
end
method_order(::StormerVerlet) = 2
Base.show(io::IO, m::StormerVerlet) = print(io, "StormerVerlet(variant = :", m.variant, ")")

"""
    Yoshida4()

Compose three [`StormerVerlet`](@ref) steps to obtain order four for a
separable [`PartitionedProblem`](@ref) or exact [`SplitProblem`](@ref).
The outer weights are `w = 1/(2 − ∛2)` and the middle weight `1 − 2w`
is negative. See [Yoshida (1990)](@cite:Yoshida1990), pp. 263–265,
equations (2.11), (4.1) and (4.6).

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(Yoshida4())
4
```
"""
struct Yoshida4 <: _SplittingMethod end
method_order(::Yoshida4) = 4

"""
    Yoshida6(; solution = :A)

Compose seven [`StormerVerlet`](@ref) steps to obtain order six. Choose
`:A`, `:B` or `:C` from Table 1 of [Yoshida (1990)](@cite:Yoshida1990),
p. 267. The first choice has shorter excursions in time. The printed
numbers initialize Newton iteration on the order conditions in the
working precision. All three solutions include negative steps.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(Yoshida6(solution = :C))
6
```
"""
struct Yoshida6 <: _SplittingMethod
    solution::Symbol
    function Yoshida6(; solution = :A)
        solution in (:A, :B, :C) || throw(ArgumentError("choose solution = :A, :B or :C for Yoshida6"))
        return new(solution)
    end
end
method_order(::Yoshida6) = 6
Base.show(io::IO, m::Yoshida6) = print(io, "Yoshida6(solution = :", m.solution, ")")

"""
    BlanesMoan4()

Apply the fourth-order symmetric splitting `S₆` of [Blanes and Moan (2002)](@cite:Blanes2002),
equation (7) and Table 2, pp. 316 and 318. Seven drifts alternate with
six kicks for a separable Hamiltonian. For two flows the first takes
the drift coefficients. For more flows each kick recursively splits
the remaining flows in the same way. Some substeps go backwards.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(BlanesMoan4())
4
```
"""
struct BlanesMoan4 <: _SplittingMethod end
method_order(::BlanesMoan4) = 4

"""
    BlanesMoan6()

Apply the sixth-order symmetric splitting `S₁₀` of [Blanes and Moan (2002)](@cite:Blanes2002),
equation (7) and Table 2, pp. 316 and 318. Eleven drifts alternate with
ten kicks. The same conventions as for [`BlanesMoan4`](@ref) apply,
including negative durations and recursive splitting for additional flows.
The cost grows by a factor of about ten per additional flow.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(BlanesMoan6())
6
```
"""
struct BlanesMoan6 <: _SplittingMethod end
method_order(::BlanesMoan6) = 6

# These small polynomial systems are solved only when preparing a stepper.
# An imaginary displacement differentiates each polynomial without subtracting
# nearly equal numbers. Its truncation error is quadratic in the displacement.
function _polish_splitting!(conditions, x::Vector{W}) where {W}
    n = length(x)
    J = Matrix{W}(undef, n, n)
    δ = sqrt(eps(W))
    for _ in 1:24
        f = conditions(x)
        maximum(abs, f) <= eps(W) / 16 && return x
        for j in 1:n
            z = complex.(x)
            z[j] += im * δ
            J[:, j] .= imag.(conditions(z)) ./ δ
        end
        dx = J \ f
        x .-= dx
        maximum(abs, dx) <= 8eps(W) && break
    end
    maximum(abs, conditions(x)) <= 512eps(W) ||
        error("the splitting coefficients did not converge, try higher precision")
    return x
end

_verlet_weights(::Type{T}, ::StormerVerlet) where {T} = T[1]
function _verlet_weights(::Type{T}, ::Yoshida4) where {T}
    W = promote_type(T, Float64)
    w = inv(2 - cbrt(W(2)))
    return T[w, 1 - 2w, w]
end

# Yoshida (1990), (5.1), (5.16) and (5.18). The central weight eliminates
# the consistency condition. The remaining three equations have the simple
# moment form in Hairer, Lubich and Wanner (2006), Example V.3.5, p. 155.
function _yoshida_weights(x)
    w1, w2, w3 = x
    return [w3, w2, w1, 1 - 2sum(x), w1, w2, w3]
end
function _yoshida_conditions(x)
    w = _yoshida_weights(x)
    mid = cumsum(w) .- w ./ 2
    return [sum(w .^ 3), sum(w .^ 5), sum(w .^ 3 .* mid .^ 2)]
end
function _verlet_weights(::Type{T}, m::Yoshida6) where {T}
    W = promote_type(T, Float64)
    x = if m.solution === :A
        W[-0.117767998417887e1, 0.235573213359357, 0.784513610477560]
    elseif m.solution === :B
        W[-0.213228522200144e1, 0.426068187079180e-2, 0.143984816797678e1]
    else
        W[0.152886228424922e-2, -0.214403531630539e1, 0.144778256239930e1]
    end
    return T.(_yoshida_weights(_polish_splitting!(_yoshida_conditions, x)))
end

# Interleave the two palindromes of Blanes and Moan (2002), Table 2.
function _aba_weights(a, b)
    W = promote_type(eltype(a), eltype(b))
    half = W[]
    for j in eachindex(a)
        push!(half, a[j], j == length(a) ? one(W)/2 - sum(b) : b[j])
    end
    return [half; 1 - 2sum(a); reverse(half)]
end

# Match a word in the noncommuting product of exponentials to exp(h(A+B)).
# In descending prefix length each extension uses the previous factor's
# coefficients. Palindromy removes the even degrees, leaving two and six
# independent words of lengths three and five respectively.
function _word_defect(weights::Vector{W}, word) where {W}
    n = length(word)
    c = zeros(W, n + 1)
    c[1] = one(W)
    for (i, w) in enumerate(weights)
        letter = isodd(i) ? 'A' : 'B'
        for j in n:-1:1
            term = one(W)
            for k in j:-1:1
                word[k] == letter || break
                term *= w / (j - k + 1)
                c[j+1] += term * c[k]
            end
        end
    end
    return c[end] - one(W) / factorial(n)
end

function _bm_weights(::Type{T}, ::BlanesMoan4) where {T}
    W = promote_type(T, Float64)
    a = parse.(W, ["0.0792036964311957", "0.353172906049774", "-0.0420650803577195"])
    b = parse.(W, ["0.209515106613362", "-0.143851773179818"])
    # Hold the three free parameters at the published decimals.
    if eps(W) < eps(Float64)
        _polish_splitting!(b) do β
            w = _aba_weights(a, β)
            [_word_defect(w, word) for word in ("AAB", "ABB")]
        end
    end
    return T.(_aba_weights(a, b))
end

function _bm_weights(::Type{T}, ::BlanesMoan6) where {T}
    W = promote_type(T, Float64)
    a1 = parse(W, "0.0502627644003922")
    x = parse.(W, ["0.413514300428344", "0.0450798897943977", "-0.188054853819569",
                   "0.541960678450780", "0.148816447901042", "-0.132385865767784",
                   "0.067307604692185", "0.432666402578175"])
    # The first coefficient fixes the one remaining degree of freedom.
    weights(y) = _aba_weights([a1; y[1:4]], y[5:8])
    if eps(W) < eps(Float64)
        _polish_splitting!(x) do y
            w = weights(y)
            [_word_defect(w, word) for word in
                ("AAB", "ABB", "AAAAB", "AAABB", "AABAB", "AABBB", "ABABB", "ABBBB")]
        end
    end
    return T.(weights(x))
end

struct _SplitStages{T,S} <: _GeometricStages
    indices::Vector{Int}
    weights::Vector{T}
    times::Vector{T}
    rate::S
end

function _split_sequence(::Type{T}, m::SymplecticEuler, n, paired) where {T}
    return m.order === :qp ? collect(1:n) : collect(n:-1:1), ones(T, n)
end

function _split_sequence(::Type{T}, m::Union{StormerVerlet,Yoshida4,Yoshida6}, n, paired) where {T}
    position = m isa StormerVerlet && m.variant === :position
    firsthalf = paired != position ? (n:-1:1) : (1:n)
    indices, steps = Int[], T[]
    for w in _verlet_weights(T, m)
        for i in 1:(2n-1)
            j = firsthalf[min(i, 2n-i)]
            if i == 1 && !isempty(steps)
                steps[end] += w/2   # consecutive half steps of the same flow
            else
                push!(indices, j)
                push!(steps, i == n ? w : w/2)
            end
        end
    end
    return indices, steps
end

function _split_sequence(::Type{T}, m::Union{BlanesMoan4,BlanesMoan6}, n, paired) where {T}
    w = _bm_weights(T, m)
    indices, steps = Int[], T[]
    function compose(first, scale)
        for (i, fraction) in enumerate(w)
            if iseven(i) && first + 1 < n
                compose(first + 1, scale * fraction)
            else
                push!(indices, isodd(i) ? first : first + 1)
                push!(steps, scale * fraction)
            end
        end
    end
    compose(1, one(T))
    return indices, steps
end

function make_kernel(m::_SplittingMethod, p::AbstractTimeProblem, u)
    p isa _SplitOrPair || throw(ArgumentError(
        "use $(nameof(typeof(m))) with PartitionedProblem or SplitProblem, or choose GaussLegendreRK for a semilinear equation"))
    T = real_type(u)
    paired = p isa PartitionedProblem
    indices, weights = _split_sequence(T, m, paired ? 2 : length(p.flows), paired)
    # For q′ = f(p,t) and p′ = g(q,t), append one clock to each variable.
    # A drift reads the momentum clock and advances the position clock.
    # For given subflows only the first one advances the physical clock.
    times = similar(weights)
    tq = tp = zero(T)
    for i in eachindex(indices)
        first = indices[i] == 1
        times[i] = paired && first ? tp : tq
        if first
            tq += weights[i]
        else
            tp += weights[i]
        end
    end
    return _SplitStages(indices, weights, times, paired ? new_state(u) : nothing)
end

make_kernel(::Union{LawsonMethod,ExponentialMethod,LawsonAdamsBashforth}, ::_SplitOrPair, u) =
    throw(ArgumentError("choose a splitting such as StormerVerlet for a partitioned or split problem"))

# Keep the callable type visible for each member of a heterogeneous tuple.
@inline function _apply_flow!(flows, j, u, t, h)
    if j == 1
        first(flows)(u, t, h)
    else
        _apply_flow!(Base.tail(flows), j - 1, u, t, h)
    end
    return nothing
end
@inline function _split_step!(u, p::SplitProblem, rate, j, t, h)
    _apply_flow!(p.flows, j, u, t, h)
end
@inline function _split_step!(u, p::PartitionedProblem, rate, j, t, h)
    if j == 1
        p.dq!(rate[1], u[1], u[2], t)
        add_state!(u[1], h, rate[1])
    else
        p.dp!(rate[2], u[1], u[2], t)
        add_state!(u[2], h, rate[2])
    end
    return nothing
end
function trial!(out, err, k::_SplitStages, p, u, t, h, keep::Bool)
    copy_state!(out, u)
    for i in eachindex(k.indices)
        p.evaluations[] += 1
        _split_step!(out, p, k.rate, k.indices[i], stage_time(t, k.times[i], h), k.weights[i] * h)
    end
    return out
end

"""
    SymmetricComposition(base::TimeMethod, weights::AbstractVector{<:Real}; order)

Advance with a symmetric one-step method over the successive durations
`weights[i] * h`. The weights must form a palindrome and sum to one.
Negative weights require a base method and a problem that admit backward
steps. The composition inherits symplecticity only if its base has it.

The caller supplies the positive even order attained after satisfying the
order conditions. Symmetry and consistency alone ensure only order two.
See [Hairer, Lubich and Wanner (2006)](@cite:Hairer2002), pp. 154–155.
For example, the triple jump of [Yoshida (1990)](@cite:Yoshida1990),
equation (4.6), raises the implicit midpoint rule to order four.

```jldoctest
julia> using WaveTimeSteppers

julia> w = 1/(2 - cbrt(2.0));

julia> m = SymmetricComposition(GaussLegendreRK(1), [w, 1-2w, w]; order = 4);

julia> u = [1.0];

julia> evolve!(u, SemilinearProblem((r,u,t) -> (r .= .-u)), 1.0; step = 0.05, method = m);

julia> abs(u[1] - exp(-1)) < 1e-6
true
```
"""
struct SymmetricComposition{B<:TimeMethod,T<:Real} <: TimeMethod
    base::B
    weights::Vector{T}
    order::Int
    function SymmetricComposition(base::TimeMethod, weights::AbstractVector{<:Real}; order::Integer)
        order > 0 && iseven(order) || throw(ArgumentError("give the positive even order of the symmetric composition"))
        is_time_symmetric(base) || throw(ArgumentError(
            "choose a time-symmetric one-step base such as StormerVerlet, ImplicitMidpoint, AverageVectorField, GaussLegendreRK or Magnus2 (got $(nameof(typeof(base))))"))
        !isempty(weights) && all(isfinite, weights) && weights == reverse(weights) ||
            throw(ArgumentError("give a nonempty palindrome of finite composition weights"))
        w = collect(weights)
        total = sum(w)
        isfinite(total) && abs(total - 1) <= 8eps(float(one(total))) * sum(abs, w) ||
            throw(ArgumentError("composition weights must sum to one (got $total)"))
        return new{typeof(base),eltype(w)}(base, w, Int(order))
    end
end
method_order(m::SymmetricComposition) = m.order
has_error_estimate(::SymmetricComposition) = false
needs_rotation(::SymmetricComposition) = false
allows_relaxation(::SymmetricComposition) = false
allows_noise(::SymmetricComposition) = false
is_time_symmetric(::Union{StormerVerlet,Yoshida4,Yoshida6,BlanesMoan4,BlanesMoan6,SymmetricComposition}) = true
Base.show(io::IO, m::SymmetricComposition) =
    print(io, "SymmetricComposition(", m.base, ", ", m.weights, "; order = ", m.order, ")")

struct _CompositionStages{K,T,S} <: _GeometricStages
    base::K
    weights::Vector{T}
    scratch::S
end
function make_kernel(m::SymmetricComposition, p::AbstractTimeProblem, u)
    weights = filter(!iszero, real_type(u).(m.weights))
    return _CompositionStages(make_kernel(m.base, p, u), weights, new_state(u))
end
function trial!(out, err, k::_CompositionStages, p, u, t, h, keep::Bool)
    current, target = u, isodd(length(k.weights)) ? out : k.scratch
    start, elapsed = t.first, zero(t.first)
    for i in eachindex(k.weights)
        substep = h * k.weights[i]
        elapsed += substep
        stop = i == length(k.weights) ? t.last : t.first + elapsed
        forget!(k.base)
        trial!(target, nothing, k.base, p, current, StepTimes(start, stop), substep, false)
        start, current = stop, target
        target = target === out ? k.scratch : out
    end
    return out
end

# In-place elimination for the small coupled systems. A periodic box may
# have a free potential. Leave a nonpivot variable at zero in the correction
# and verify *all* original equations after updating, including skipped rows.
function _geometric_solve!(A, b, free = nothing)
    n = length(b)
    T = eltype(b)
    threshold = free === nothing ? zero(real(T)) : 16eps(T) * maximum(abs, A)
    row = 1
    @inbounds for j in 1:n
        pivot = row
        for i in (row+1):n
            abs(A[i,j]) > abs(A[pivot,j]) && (pivot = i)
        end
        if abs(A[pivot,j]) <= threshold
            free === nothing && throw(DomainError(j,
                "singular coupled stage matrix, shorten the step or check the Jacobian"))
            free[j] = true
            continue
        end
        free === nothing || (free[j] = false)
        if pivot != row
            for k in j:n
                A[row,k], A[pivot,k] = A[pivot,k], A[row,k]
            end
            b[row], b[pivot] = b[pivot], b[row]
        end
        for i in (row+1):n
            iszero(A[i,j]) && continue
            a = A[i,j] / A[row,j]
            for k in (j+1):n
                A[i,k] -= a * A[row,k]
            end
            b[i] -= a * b[row]
        end
        row += 1
    end
    @inbounds for j in n:-1:1
        if free !== nothing && free[j]
            b[j] = zero(T)
        else
            row -= 1
            x = b[row]
            for k in (j+1):n
                x -= A[row,k] * b[k]
            end
            b[j] = x / A[row,j]
        end
    end
    return b
end

function _geometric_options(tol, maxiter)
    tol === nothing || (tol isa Real && isfinite(tol) && tol > 0) ||
        throw(ArgumentError("choose a positive finite tol or nothing for the precision of the state"))
    maxiter isa Integer && maxiter > 0 || throw(ArgumentError("give a positive integer maxiter"))
    return nothing
end
function _geometric_tol(::Type{T}, tol) where {T}
    value = tol === nothing ? 16eps(T) : T(tol)
    isfinite(value) && value > 0 || throw(ArgumentError("use a tolerance representable in the state precision $T"))
    return value
end

"""
    GaussLegendreRK(stages::Integer = 2; tol = nothing, maxiter = 40,
                    jacobian = nothing, solver = :auto)

Use Gauss collocation with `s = stages ⩾ 1` and order `2s` on a
[`SemilinearProblem`](@ref) or [`PartitionedProblem`](@ref).
One stage gives implicit midpoint. The exact stage solution preserves
quadratic first integrals and yields a symplectic map on canonical
Hamiltonian systems. Numerical conservation is limited by the iteration
and rounding errors. See [Hairer, Lubich and Wanner (2006)](@cite:Hairer2002),
pp. 31, 34 and Theorem VI.4.2, p. 192.

The increment equations are `Zᵢ = h ∑ⱼ Aᵢⱼ F(u + Zⱼ, t + cⱼh)`, with the
full rate `F`, following [Hairer and Wanner (1996)](@cite:Hairer1996),
pp. 118–119. The default iteration uses shifted linear solves for a
semilinear equation and switches to coupled Newton steps if progress
stalls. For stiff diagonal and paired modes the linear solve couples
all stages within each mode independently. Select `:fixedpoint` to
exclude the dense Newton solve or `:newton` to
start with it. The stopping tolerance defaults to `16eps(T)` relative
to the sizes of the state and increments.
If the solve fails, shorten the step or increase `maxiter`.

Supply `jacobian(J, y, t)` to fill the full derivative of `F`, including
the linear part, and use Newton from the start. A matrix or a function
`jacobian(y, t)` returning one also works. The coordinates follow the
arrays in [`components`](@ref) in column-major order, with each complex
number represented by its real and imaginary parts consecutively.
Without a derivative, Newton uses centred differences in these real
coordinates. Its storage grows quadratically with the product of the
stage count and the real state dimension.

```jldoctest
julia> using WaveTimeSteppers

julia> rotation = SemilinearProblem((r,u,t) -> fill!(r, 0), DiagonalLinear(-im));

julia> u = ComplexF64[1];

julia> evolve!(u, rotation, 1.0; step = 0.1, method = GaussLegendreRK(2));

julia> abs(abs2(u[1]) - 1) < 1e-14 && abs(u[1] - cis(-1)) < 2e-7
true
```
"""
struct GaussLegendreRK{R,J} <: SymplecticMethod
    stages::Int
    tol::R
    maxiter::Int
    jacobian::J
    solver::Symbol
    function GaussLegendreRK(stages::Integer = 2; tol = nothing, maxiter = 40, jacobian = nothing, solver = :auto)
        stages >= 1 || throw(ArgumentError("GaussLegendreRK needs at least one stage"))
        _geometric_options(tol, maxiter)
        solver in (:auto, :fixedpoint, :newton) || throw(ArgumentError(
            "choose solver = :auto, :fixedpoint or :newton for GaussLegendreRK"))
        solver === :fixedpoint && jacobian !== nothing && throw(ArgumentError(
            "a supplied Jacobian requires solver = :newton or :auto"))
        return new{typeof(tol),typeof(jacobian)}(Int(stages), tol, Int(maxiter), jacobian, solver)
    end
end
method_order(m::GaussLegendreRK) = 2m.stages
is_time_symmetric(::GaussLegendreRK) = true
function Base.show(io::IO, m::GaussLegendreRK)
    print(io, "GaussLegendreRK(", m.stages)
    m.tol === nothing || print(io, ", tol = ", m.tol)
    m.maxiter == 40 || print(io, ", maxiter = ", m.maxiter)
    m.jacobian === nothing || print(io, ", jacobian = ", m.jacobian)
    m.solver === :auto || print(io, ", solver = :", m.solver)
    print(io, ")")
end

# The dense Newton workspace is needed only if the iteration switches to it.
struct _GaussNewton{T}
    matrix::Matrix{T}
    jacobian::Matrix{T}
    rhs::Vector{T}
    point::Vector{T}
    plus::Vector{T}
    minus::Vector{T}
end
function _GaussNewton(::Type{T}, n, s) where {T}
    return _GaussNewton(zeros(T, n*s, n*s), zeros(T, n, n), zeros(T, n*s),
                        zeros(T, n), zeros(T, n), zeros(T, n))
end

struct _GaussBlock{T,R}
    size_bound::T
    matrix::Matrix{R}
    rhs::Vector{R}
end

_gauss_block(L, u, s) = nothing
function _gauss_block(L::Union{DiagonalLinear,PairLinear}, u, s)
    T = real_type(u)
    R = promote_type(map(eltype, components(u))...)
    entries = L isa DiagonalLinear ? L.rates : (L.a, L.b, L.c, L.d)
    bound = maximum(x -> x === nothing ? zero(T) : maximum(abs, x), entries; init = zero(T))
    n = s == 1 || !has_linear(L) ? 0 : L isa DiagonalLinear ? s : 2s
    return _GaussBlock(T(bound), zeros(R, n, n), zeros(R, n))
end

mutable struct _GaussStages{T,S,J,C,B} <: _GeometricStages
    const c::Vector{T}
    const A::Matrix{T}
    const b::Vector{T}
    const d::Vector{T}
    const tol::T
    const maxiter::Int
    const solver::Symbol
    const jacobian::J
    const z::Vector{S}
    const rates::Vector{S}
    const residuals::Vector{S}
    const stage::S
    const extra::S
    const linear::S
    const cache::C
    const block::B
    newton::Union{Nothing,_GaussNewton{T}}
end

function make_kernel(m::GaussLegendreRK, p::AbstractTimeProblem, u)
    p isa Union{SemilinearProblem,PartitionedProblem} || throw(ArgumentError(
        "GaussLegendreRK needs a SemilinearProblem or PartitionedProblem supplying the rates"))
    T, s = real_type(u), m.stages
    c, A, b = gauss_legendre_tableau(T, s)
    d = transpose(A) \ b    # the increment endpoint formula (IV.8.2b)
    work() = [new_state(u) for _ in 1:s]
    # Capture the typed nodes instead of a DataType in the comprehension.
    # Julia 1.10 then infers the cache and the whole stepper concretely.
    cache = [ShiftedCache(eltype(c)) for _ in 1:s]
    return _GaussStages(c, A, b, d, _geometric_tol(T, m.tol), m.maxiter, m.solver,
                        m.jacobian, work(), work(), work(), new_state(u), new_state(u),
                        new_state(u), cache, _gauss_block(problem_linear(p), u, s), nothing)
end

@inline function _gauss_rate!(rate, p::PartitionedProblem, y, t, scratch)
    p.evaluations[] += 2
    p.dq!(rate[1], y[1], y[2], t)
    p.dp!(rate[2], y[1], y[2], t)
    return rate
end
@inline function _gauss_rate!(rate, p::SemilinearProblem, y, t, scratch)
    p.nonlinear!(rate, y, t)
    if p.linear isa OperatorLinear
        apply_linear!(scratch, p.linear, y)
        add_state!(rate, 1, scratch)
    else
        add_linear!(rate, 1, p.linear, y)
    end
    return rate
end

function _gauss_residual!(k, p, u, t, h)
    for i in eachindex(k.c)
        y = add_state!(copy_state!(k.stage, u), 1, k.z[i])
        _gauss_rate!(k.rates[i], p, y, stage_time(t, k.c[i], h), k.linear)
    end
    worst = zero(h)
    for i in eachindex(k.c)
        r = zero_state!(k.residuals[i])
        for j in eachindex(k.c)
            add_state!(r, h * k.A[i,j], k.rates[j])
        end
        add_state!(r, -1, k.z[i])
        worst = max(worst, largest(r))
    end
    return worst
end

# A complex field can have a nonholomorphic force such as |u|²u. Keep both
# real coordinates even for such a field when forming the coupled equations.
function _gauss_pack!(dest, u, offset = 0)
    for field in components(u), x in field
        dest[offset += 1] = real(x)
        if x isa Complex
            dest[offset += 1] = imag(x)
        end
    end
    return dest
end
function _gauss_unpack!(u, src, offset = 0)
    for field in components(u), i in eachindex(field)
        x = src[offset += 1]
        field[i] = eltype(field) <: Complex ? complex(x, src[offset += 1]) : x
    end
    return u
end

function _gauss_jacobian!(w, k, p, y, t, jac)
    J = w.jacobian
    if jac isa AbstractMatrix
        size(jac) == size(J) || throw(DimensionMismatch("give a full rate Jacobian of size $(size(J))"))
        copyto!(J, jac)
    elseif applicable(jac, J, y, t)
        fill!(J, zero(eltype(J)))
        jac(J, y, t)
    elseif applicable(jac, y, t)
        values = jac(y, t)
        size(values) == size(J) || throw(DimensionMismatch("return a full rate Jacobian of size $(size(J))"))
        copyto!(J, values)
    else
        throw(ArgumentError("give a full Jacobian matrix or a callback jacobian(J, y, t)"))
    end
    return J
end

function _gauss_jacobian!(w, k, p, y, t, ::Nothing)
    x = _gauss_pack!(w.point, y)
    T = eltype(x)
    scale = cbrt(eps(T))
    for j in eachindex(x)
        v = x[j]
        δ = scale * max(one(T), abs(v))
        x[j] = v + δ
        _gauss_rate!(k.extra, p, _gauss_unpack!(y, x), t, k.linear)
        _gauss_pack!(w.plus, k.extra)
        x[j] = v - δ
        _gauss_rate!(k.extra, p, _gauss_unpack!(y, x), t, k.linear)
        _gauss_pack!(w.minus, k.extra)
        for i in eachindex(x)
            w.jacobian[i,j] = (w.plus[i] - w.minus[i]) / ((v + δ) - (v - δ))
        end
        x[j] = v
    end
    return w.jacobian
end

function _gauss_newton!(k, p, u, t, h)
    if k.newton === nothing
        n = sum(f -> length(f) * (eltype(f) <: Complex ? 2 : 1), components(u))
        k.newton = _GaussNewton(typeof(h), n, length(k.c))
    end
    w = k.newton
    n = length(w.point)
    for j in eachindex(k.c)
        y = add_state!(copy_state!(k.stage, u), 1, k.z[j])
        J = _gauss_jacobian!(w, k, p, y, stage_time(t, k.c[j], h), k.jacobian)
        _gauss_pack!(w.rhs, k.residuals[j], (j-1)*n)
        for i in eachindex(k.c), b in 1:n, a in 1:n
            w.matrix[(i-1)*n+a, (j-1)*n+b] = (i == j && a == b) - h*k.A[i,j]*J[a,b]
        end
    end
    _geometric_solve!(w.matrix, w.rhs)
    for i in eachindex(k.c)
        _gauss_unpack!(k.extra, w.rhs, (i-1)*n)
        add_state!(k.z[i], 1, k.extra)
    end
    return maximum(abs, w.rhs)
end

# Solve (I - h A ⊗ L) ΔZ = residual one wave number at a time. The
# temporary matrix is s × s or 2s × 2s regardless of the spatial grid.
function _gauss_modes!(k, L::DiagonalLinear, h, block)
    D, r = block.matrix, block.rhs
    ntuple(Val(length(L.rates))) do field
        λ = L.rates[field]
        if λ !== nothing
            for mode in eachindex(λ)
                for j in eachindex(k.c)
                    r[j] = components(k.residuals[j])[field][mode]
                    for i in eachindex(k.c)
                        D[i,j] = (i == j) - h*k.A[i,j]*λ[mode]
                    end
                end
                _geometric_solve!(D, r)
                for i in eachindex(k.c)
                    components(k.residuals[i])[field][mode] = r[i]
                end
            end
        end
        nothing
    end
    return nothing
end

_gauss_entry(x::Number, i) = x
_gauss_entry(x, i) = x[i]
function _gauss_modes!(k, L::PairLinear, h, block)
    D, r = block.matrix, block.rhs
    for mode in eachindex(first(components(k.residuals[1])))
        a, b, c, d = map(x -> _gauss_entry(x, mode), (L.a, L.b, L.c, L.d))
        for j in eachindex(k.c)
            x, y = components(k.residuals[j])
            r[2j-1], r[2j] = x[mode], y[mode]
            for i in eachindex(k.c)
                α = h*k.A[i,j]
                D[2i-1,2j-1], D[2i-1,2j] = (i == j) - α*a, -α*b
                D[2i,2j-1], D[2i,2j] = -α*c, (i == j) - α*d
            end
        end
        _geometric_solve!(D, r)
        for i in eachindex(k.c)
            x, y = components(k.residuals[i])
            x[mode], y[mode] = r[2i-1], r[2i]
        end
    end
    return nothing
end

function _gauss_fixedpoint!(k, L, h)
    change = zero(h)
    block = k.block
    coupled = block !== nothing && !isempty(block.rhs) && abs(h)*block.size_bound >= 1
    coupled && _gauss_modes!(k, L, h, block)
    for i in eachindex(k.c)
        r = k.residuals[i]
        if !coupled && has_linear(L)
            solve_shifted!(k.extra, L, h*k.A[i,i], r; cache = k.cache[i])
            r = k.extra
        end
        add_state!(k.z[i], 1, r)
        change = max(change, largest(r))
    end
    return change
end

function _gauss_endpoint!(out, k, u, h, increments)
    result = zero_state!(k.extra)
    for i in eachindex(k.c)
        if increments
            add_state!(result, k.d[i], k.z[i])
        else
            add_state!(result, h*k.b[i], k.rates[i])
        end
    end
    return add_state!(copy_state!(out, u), 1, result)
end

function trial!(out, err, k::_GaussStages, p, u, t, h, keep::Bool)
    foreach(zero_state!, k.z)
    newton = k.solver === :newton || k.jacobian !== nothing
    previous = oftype(h, Inf)
    u_scale = largest(u)
    for iteration in 1:(k.maxiter+1)
        residual = _gauss_residual!(k, p, u, t, h)
        limit = k.tol * max(u_scale, maximum(largest, k.z))
        isfinite(residual) || break
        residual <= limit && return _gauss_endpoint!(out, k, u, h, false)
        iteration > k.maxiter && break
        if k.solver === :auto && (residual >= previous * 3/4 || iteration > k.maxiter ÷ 2)
            newton = true
        end
        if newton
            change = _gauss_newton!(k, p, u, t, h)
        else
            try
                change = _gauss_fixedpoint!(k, problem_linear(p), h)
            catch ex
                # A diagonal shift can be singular even when the coupled
                # collocation matrix is nonsingular. Restart from zero.
                k.solver === :auto && ex isa DomainError || rethrow()
                foreach(zero_state!, k.z)
                newton = true
                continue
            end
        end
        isfinite(change) || break
        # Re-evaluating a very stiff rate can amplify the last rounding
        # error in u + Z. In this case form the endpoint from Z directly.
        if change <= limit
            return _gauss_endpoint!(out, k, u, h, true)
        end
        previous = residual
    end
    throw(DomainError(h, "GaussLegendreRK failed to converge at t = $(t.first), shorten the step, check the Jacobian or increase maxiter"))
end
