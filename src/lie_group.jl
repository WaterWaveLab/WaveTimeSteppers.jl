# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export LieGroupMethod, LieGroupProblem, LinearNonautonomousProblem
export RKMK2, RKMK3, RKMK4, Magnus2, Magnus4, Magnus6, CommutatorFree4

"""
    LieGroupMethod <: TimeMethod

Group methods advance a matrix increment in a Lie algebra and apply its
action to the state. The distinction between an action on vectors and
conjugation on matrices is explained by [Christiansen et al. (2011)](@cite:Christiansen2011),
pages 12–13. These methods take a fixed `step` and provide no embedded
error estimate. They exclude relaxation along a chord and additive noise.

```jldoctest
julia> using WaveTimeSteppers

julia> RKMK4() isa LieGroupMethod && !has_error_estimate(Magnus6())
true
```
"""
abstract type LieGroupMethod <: TimeMethod end
abstract type AbstractLieProblem <: AbstractTimeProblem end

function lie_action(action)
    if action isa Symbol && action ∉ (:left, :right, :adjoint) || action === nothing
        throw(ArgumentError("choose action = :left, :right, :adjoint or a function of (Ω, Y)"))
    end
    return action
end

function lie_chart(retract)
    retract === :exp || retract === :cayley ||
        throw(ArgumentError("choose retract = :exp or :cayley"))
    return retract
end

"""
    LieGroupProblem(generator!; action = :left, retract = :exp,
                    energy = nothing, model = nothing)

Advance `Y′ = A(Y,t)Y` with `action = :left`, `Y′ = YA(Y,t)` with `:right`,
or `Y′ = [A(Y,t),Y]` with `:adjoint`. Conjugation by the step matrix
preserves the spectrum in exact arithmetic. The action conventions follow
[Iserles et al. (2000)](@cite:Iserles2000), equations (2.47) and (3.4), and
[Christiansen et al. (2011)](@cite:Christiansen2011), page 13.

The function `generator!(A, Y, t)` fills a square rate matrix in inverse
time units without modifying `Y`. Its size is the number of rows of `Y`,
or the number of columns for a right action. A left action also accepts a
vector. Conjugation requires a square state. A custom left action
`action(Ω, Y)` returns the state transformed by `exp(Ω)`, with a square
increment of dimension `size(Y, 1)`. Use exponential coordinates for it.

The default method is [`RKMK4`](@ref). A method may override the problem's
choice of `:exp` or `:cayley`, the latter for quadratic groups. The optional
function `energy(Y)` measures an invariant without imposing it. Use `model`
to distinguish equations when resuming a run.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LieGroupProblem((A, y, t) -> (A .= [0 -1; 1 0]));

julia> y = [1.0, 0.0];

julia> evolve!(y, p, π/2; step = 0.1);

julia> y ≈ [0, 1]
true
```
"""
struct LieGroupProblem{F,A,E,M} <: AbstractLieProblem
    generator!::F
    action::A
    retract::Symbol
    energy::E
    model::M
end
function LieGroupProblem(generator!; action = :left, retract = :exp, energy = nothing, model = nothing)
    generator! === nothing && throw(ArgumentError("supply a generator!(A, Y, t) that fills A"))
    return LieGroupProblem(generator!, lie_action(action), lie_chart(retract), energy, model)
end

"""
    LinearNonautonomousProblem(generator!; action = :left, model = nothing)

Advance `Y′ = A(t)Y` on a vector or matrix. The callback `generator!(A, t)`
must write all entries of the square matrix in inverse time units, or in
inverse length units for spatial propagation. The available actions and
matrix sizes are those of [`LieGroupProblem`](@ref).

The default [`Magnus4`](@ref) uses two samples. Other choices are
[`Magnus2`](@ref), [`Magnus6`](@ref), [`CommutatorFree4`](@ref) and the
Runge–Kutta–Munthe-Kaas methods. See [Blanes et al. (2009)](@cite:Blanes2009),
Section 5.4. Record parameters such as a spectral parameter in `model`
when restarting.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LinearNonautonomousProblem((A, t) -> (A[1, 1] = -t));

julia> y = [1.0];

julia> evolve!(y, p, 1; step = 0.25);

julia> y[1] ≈ exp(-0.5)
true
```
"""
struct LinearNonautonomousProblem{F,A,M} <: AbstractLieProblem
    generator!::F
    action::A
    model::M
end
function LinearNonautonomousProblem(generator!; action = :left, model = nothing)
    generator! === nothing && throw(ArgumentError("supply a generator!(A, t) that fills A"))
    return LinearNonautonomousProblem(generator!, lie_action(action), model)
end

const MatrixActionProblem = Union{LieGroupProblem,LinearNonautonomousProblem}
Base.show(io::IO, p::MatrixActionProblem) =
    print(io, nameof(typeof(p)), " with ", p.action isa Symbol ? p.action : "custom", " action")

"""
    RKMK2(; retract = nothing)

Take a second-order explicit midpoint step in local coordinates using
Runge's two stages from [Hairer et al. (2006)](@cite:Hairer2002), equation
(1.3) of Chapter II, in the construction of [Iserles et al. (2000)](@cite:Iserles2000),
equation (3.4). Use the chart of the problem or set `retract` to `:exp`
or `:cayley`. Give a fixed step.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(RKMK2(retract = :cayley))
2
```
"""
struct RKMK2 <: LieGroupMethod
    retract::Union{Nothing,Symbol}
    RKMK2(; retract = nothing) = new(isnothing(retract) ? nothing : lie_chart(retract))
end

"""
    RKMK3(; retract = nothing)

Apply Kutta's three-stage third-order formula, tableau RK32 of
[Butcher (2016)](@cite:Butcher2016), page 99, to the local equation
of [Iserles et al. (2000)](@cite:Iserles2000), equation (3.2).
Exponential coordinates use the double commutator. The default chart
is inherited from the problem. Set `retract = :exp` or `:cayley` to
override it and give a fixed step.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(RKMK3())
3
```
"""
struct RKMK3 <: LieGroupMethod
    retract::Union{Nothing,Symbol}
    RKMK3(; retract = nothing) = new(isnothing(retract) ? nothing : lie_chart(retract))
end

"""
    RKMK4(; retract = nothing)

Apply classical fourth-order Runge–Kutta to the Lie algebra equation
of Munthe-Kaas in [Hairer et al. (2006)](@cite:Hairer2002), Algorithm IV.8.3.
Each fixed step uses four generator evaluations. The chart defaults to
the problem's choice. Set `retract = :exp` for the Bernoulli expansion
through degree three or `:cayley` for the exact Cayley differential on
a quadratic group. Group membership alone does not ensure conservation
of a nonlinear energy.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LieGroupProblem((A, Y, t) -> (A .= [0 -1; 1 0]); action = :right);

julia> Y = [1.0 0.0];

julia> step!(Y, TimeStepper(p, Y; method = RKMK4()), 0.2) ≈ [cos(0.2) -sin(0.2)]
true
```
"""
struct RKMK4 <: LieGroupMethod
    retract::Union{Nothing,Symbol}
    RKMK4(; retract = nothing) = new(isnothing(retract) ? nothing : lie_chart(retract))
end
const RKMKMethod = Union{RKMK2,RKMK3,RKMK4}
function Base.show(io::IO, m::RKMKMethod)
    print(io, nameof(typeof(m)), "(")
    isnothing(m.retract) || print(io, "retract = :", m.retract)
    print(io, ")")
end

"""
    Magnus2()

Advance a [`LinearNonautonomousProblem`](@ref) by the exponential of
the midpoint generator times the step length. The symmetric second-order
rule uses one sample per step, as in [Blanes et al. (2009)](@cite:Blanes2009),
Section 5.5.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LinearNonautonomousProblem((A, t) -> fill!(A, t));

julia> step!([1.0], TimeStepper(p, [1.0]; method = Magnus2()), 1) ≈ [exp(0.5)]
true
```
"""
struct Magnus2 <: LieGroupMethod end

"""
    Magnus4()

Take a symmetric fourth-order step for a [`LinearNonautonomousProblem`](@ref).
Two Gauss samples determine one commutator and one exponential according
to [Blanes et al. (2009)](@cite:Blanes2009), equation (254).
Use a fixed step that resolves changes in the generator.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LinearNonautonomousProblem((A, t) -> fill!(A, t^3));

julia> step!([1.0], TimeStepper(p, [1.0]; method = Magnus4()), 1) ≈ [exp(0.25)]
true
```
"""
struct Magnus4 <: LieGroupMethod end

"""
    Magnus6()

Take a symmetric sixth-order step for a [`LinearNonautonomousProblem`](@ref)
with three Gauss samples. The moments of [Blanes et al. (2000)](@cite:Blanes2000a),
equation (41), enter the three-commutator form in [Blanes et al. (2009)](@cite:Blanes2009),
equations (251) and (257). One exponential suffices. Sixth order assumes
a smooth generator on the step.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LinearNonautonomousProblem((A, t) -> fill!(A, t^5));

julia> step!([1.0], TimeStepper(p, [1.0]; method = Magnus6()), 1) ≈ [exp(1/6)]
true
```
"""
struct Magnus6 <: LieGroupMethod end

"""
    CommutatorFree4()

Take a symmetric fourth-order step for a [`LinearNonautonomousProblem`](@ref).
The two exponentials of [Blanes and Moan (2000)](@cite:Blanes2000), equation
(12), use opposite combinations of the same two Gauss samples and no
commutators. The first exponential applied weights the earlier sample
by `1/4 + √3/6` and the later one by `1/4 − √3/6`. These weights follow
from the moments in equations (247)–(249) and the composition (292) of
[Blanes et al. (2009)](@cite:Blanes2009). The coefficients printed below
their equation (294) would double the increment for a constant generator.

```jldoctest
julia> using WaveTimeSteppers

julia> p = LinearNonautonomousProblem((A, t) -> fill!(A, -1));

julia> step!([1.0], TimeStepper(p, [1.0]; method = CommutatorFree4()), 1) ≈ [exp(-1)]
true
```
"""
struct CommutatorFree4 <: LieGroupMethod end
const MagnusMethod = Union{Magnus2,Magnus4,Magnus6,CommutatorFree4}

method_order(::Union{RKMK2,Magnus2}) = 2
method_order(::RKMK3) = 3
method_order(::Union{RKMK4,Magnus4,CommutatorFree4}) = 4
method_order(::Magnus6) = 6
has_error_estimate(::LieGroupMethod) = false
needs_rotation(::LieGroupMethod) = false
allows_relaxation(::LieGroupMethod) = false
allows_noise(::LieGroupMethod) = false
is_time_symmetric(::MagnusMethod) = true
default_method(::LieGroupProblem) = RKMK4()
default_method(::LinearNonautonomousProblem) = Magnus4()
problem_energy(p::LieGroupProblem) = p.energy
problem_model(p::AbstractLieProblem) = p.model
# An empty diagonal part is the core's storage-ready representation
# of zero. A mismatched Lawson method constructs its rotation before
# make_kernel can explain why that method cannot act on a group.
problem_linear(::AbstractLieProblem) = DiagonalLinear()

# Count only the actual stages, including those for a requested sample.
# The user's problem can seed independent trajectories.
mutable struct LieField{F}
    const f!::F
    evaluations::Int
end
@inline function (f::LieField)(A, args::Vararg{Any,N}) where {N}
    fill!(A, eltype(A)(NaN))
    f.evaluations += 1
    f.f!(A, args...)
    all(isfinite, A) || throw(ArgumentError(
        "the vector field left unwritten or nonfinite entries, fill the entire matrix with finite values"))
    return nothing
end
lie_count(::Any) = 0
lie_count(f::LieField) = f.evaluations
problem_evaluations(p::MatrixActionProblem) = lie_count(p.generator!)
adapt_problem(p::LieGroupProblem, u) =
    LieGroupProblem(LieField(p.generator!, 0), p.action, p.retract, p.energy, p.model)
adapt_problem(p::LinearNonautonomousProblem, u) =
    LinearNonautonomousProblem(LieField(p.generator!, 0), p.action, p.model)

# The algebra dimension and the state size can differ. Only a matrix
# increment is needed at each stage, even for a rectangular state.
struct LieStages{M,T,S,C,F}
    method::M
    retract::Symbol
    rule::C
    frame::F
    stage::S
    rates::Vector{Matrix{T}}
    Ω::Matrix{T}
    A::Matrix{T}
    G::Matrix{T}
    W::Matrix{T}
    Z::Matrix{T}
end

function lie_stages(method, retract, rule, frame, Y, n, count)
    square() = Matrix{eltype(Y)}(undef, n, n)
    return LieStages(method, retract, rule, frame, similar(Y), [square() for _ in 1:count],
                     square(), square(), square(), square(), square())
end

# There is no rate reuse across steps. The default memory and remember!
# methods for nothing therefore suffice, including after interpolation.
error_order(::LieStages) = 0
accept!(::LieStages, L, u, v, h, reusable) = nothing
forget!(::LieStages) = nothing

lie_table(T, ::RKMK2) = table_of(T, 2, (0, HALF), ((HALF,),), (0, 1))
lie_table(T, ::RKMK3) = table_of(T, 3, (0, HALF, 1), ((HALF,), (-1, 2)), (1//6, 2//3, 1//6))
lie_table(T, ::RKMK4) = table(T, ClassicalRK4())

function action_size(p, Y, chart)
    Y isa Union{AbstractMatrix,AbstractVector} || throw(ArgumentError(
        "supply one vector or matrix for a group action"))
    Base.require_one_based_indexing(Y)
    if p.action === :right
        Y isa AbstractMatrix || throw(DimensionMismatch("use a row matrix for right multiplication"))
        return size(Y, 2)
    elseif p.action === :adjoint
        Y isa AbstractMatrix || throw(DimensionMismatch("use a square matrix for conjugation"))
        return lie_dimension(Y)
    elseif p.action !== :left
        chart === :exp || throw(ArgumentError("use retract = :exp for a custom action(Ω, Y)"))
        applicable(p.action, Matrix{eltype(Y)}(undef, size(Y, 1), size(Y, 1)), Y) ||
            throw(ArgumentError("supply a callable action(Ω, Y) or choose action = :left"))
    end
    return size(Y, 1)
end

make_kernel(m::LieGroupMethod, p::AbstractTimeProblem, u) = throw(ArgumentError(
    "$(nameof(typeof(m))) cannot advance $(nameof(typeof(p))), use the default method for this problem"))
make_kernel(m::Union{LawsonMethod,ExponentialMethod,LawsonAdamsBashforth}, p::AbstractLieProblem, u) =
    throw(ArgumentError("use $(default_method(p)) for $(nameof(typeof(p)))"))

function make_kernel(m::RKMKMethod, p::MatrixActionProblem, Y)
    chart = something(m.retract, p isa LieGroupProblem ? p.retract : :exp)
    n = action_size(p, Y, chart)
    rule = lie_table(real(eltype(Y)), m)
    return lie_stages(m, chart, rule, nothing, Y, n, length(rule.c))
end
function make_kernel(m::MagnusMethod, p::LinearNonautonomousProblem, Y)
    n = action_size(p, Y, :exp)
    nodes, _ = gauss_legendre(real(eltype(Y)), method_order(m) ÷ 2)
    return lie_stages(m, :exp, nodes, nothing, Y, n, length(nodes))
end

function lie_map!(k)
    if k.retract === :cayley
        return lie_cayley!(k.G, k.Ω, k.W)
    end
    return lie_exp!(k.G, k.Ω, k.W)
end

function lie_apply!(out, k, action, Y)
    if !(action isa Symbol)
        result = action(k.Ω, copyto!(k.stage, Y))
        axes(result) == axes(Y) || throw(DimensionMismatch("action(Ω, Y) must return the shape of Y"))
        return copyto!(out, result)
    end
    G = lie_map!(k)
    if action === :right
        mul!(out, Y, G)
    elseif action === :adjoint
        # Solve X G = G Y. Transpose, not adjoint, works for complex
        # nonunitary G as well. Never form an explicit inverse.
        mul!(k.A, G, Y)
        copyto!(k.W, transpose(G))
        copyto!(k.Z, transpose(k.A))
        lie_solve!(k.W, k.Z)
        copyto!(out, transpose(k.Z))
    else
        mul!(out, G, Y)
    end
    return out
end

function lie_rate!(k, p::LieGroupProblem, Y, t, j)
    copyto!(k.stage, Y)
    p.generator!(k.A, k.stage, t)
    k.stage == Y || throw(ArgumentError("generator! changed Y, write only into the rate matrix A"))
end
lie_rate!(k, p::LinearNonautonomousProblem, Y, t, j) = p.generator!(k.A, t)

function lie_sum!(Ω, rates, weights, h)
    fill!(Ω, zero(eltype(Ω)))
    for j in eachindex(weights)
        if !iszero(weights[j])
            a, F = h * weights[j], rates[j]
            @. Ω += a * F
        end
    end
end

# Shared with continuous QR. Recenter the coordinates after every accepted
# step. For A(t) alone the intermediate group actions can be skipped.
function lie_rk!(out, k, p, Y, action, t, h)
    rule = k.rule
    for j in eachindex(rule.c)
        if j > 1
            lie_sum!(k.Ω, k.rates, rule.rows[j], h)
            p isa LinearNonautonomousProblem || lie_apply!(out, k, action, Y)
        end
        lie_rate!(k, p, j == 1 ? Y : out, stage_time(t, rule.c[j], h), j)
        if j == 1
            copyto!(k.rates[j], k.A)
        else
            lie_pullback!(k.rates[j], k.Ω, k.A, k.W, k.Z, k.retract, rule.order, action === :right)
        end
    end
    lie_sum!(k.Ω, k.rates, rule.b, h)
    return lie_apply!(out, k, action, Y)
end

function trial!(out, estimate, k::LieStages{<:RKMKMethod}, p::MatrixActionProblem, Y, t, h, keep)
    return lie_rk!(out, k, p, Y, p.action, t, h)
end

function trial!(out, estimate, k::LieStages{<:MagnusMethod}, p::LinearNonautonomousProblem, Y, t, h, keep)
    for j in eachindex(k.rule)
        p.generator!(k.rates[j], stage_time(t, k.rule[j], h))
    end
    return magnus_step!(out, k, k.method, p.action, Y, h)
end

function magnus_step!(out, k, ::Magnus2, action, Y, h)
    k.Ω .= h .* k.rates[1]
    return lie_apply!(out, k, action, Y)
end

# Reversing multiplication reverses the sign of every bracket.
function magnus_step!(out, k, ::Magnus4, action, Y, h)
    A, B = k.rates
    c = (action === :right ? h : -h) * sqrt(oftype(h, 3)) / 12
    commutator!(k.W, A, B)
    @. k.Ω = h * ((A + B) / 2 + c * k.W)
    return lie_apply!(out, k, action, Y)
end

function magnus_step!(out, k, ::Magnus6, action, Y, h)
    X, Ymid, Z = k.rates
    a, b, c = k.A, k.G, k.Ω
    C₁, C₂ = k.W, k.Z
    σ = action === :right ? -one(h) : one(h)
    d = sqrt(oftype(h, 15)) * h / 3
    @. a = h * Ymid
    @. b = d * (Z - X)
    @. c = (10h / 3) * ((Z - Ymid) + (X - Ymid))
    # Blanes et al. (2009), (251). The samples may now be overwritten.
    commutator!(C₁, a, b)
    @. X = 2c + σ * C₁
    commutator!(C₂, a, X)
    @. X = -20a - c + σ * C₁
    @. Ymid = b - σ * C₂ / 60
    commutator!(Z, X, Ymid)
    @. c = a + c / 12 + σ * Z / 240
    return lie_apply!(out, k, action, Y)
end

function magnus_step!(out, k, ::CommutatorFree4, action, Y, h)
    A, B = k.rates
    δ = sqrt(oftype(h, 3)) / 6
    plus, minus = one(h) / 4 + δ, one(h) / 4 - δ
    @. k.Ω = h * (plus * A + minus * B)
    lie_apply!(out, k, action, Y)
    @. k.Ω = h * (minus * A + plus * B)
    return lie_apply!(out, k, action, copyto!(k.stage, out))
end
