# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using LinearAlgebra: lu!

export EnergyProblem, EnergyStableMethod, SAVCN, SAVBDF2, RelaxedSAV, IEQCN, IEQBDF2
export AverageVectorField, modified_energy, sav_variable, default_energy_inner

"""
    default_energy_inner(a, b)

Return the real part of the Hermitian product, summed over the fields of
two states. This is a real inner product even for a complex wave. For a
uniform grid of spacing `dx`, multiply the result by `dx` to approximate
a spatial integral. The gradient must use the same weights as the inner
product, as in [Eidnes et al. (2018)](@cite:Eidnes2018), equation (2.7).

```jldoctest
julia> using WaveTimeSteppers

julia> default_energy_inner(([1.0], [im]), ([2.0], [1 + 3im]))
5.0
```
"""
default_energy_inner(a, b) = sum(map((x, y) -> real(dot(x, y)), components(a), components(b)))

"""
    EnergyProblem(mobility, linear, nonlinear_energy, nonlinear_gradient!;
                  potential_density = nothing, potential_derivative = nothing,
                  quad_weight = 1, inner = default_energy_inner, dissipative = false,
                  combined_linear = nothing, model = nothing)
    EnergyProblem(mobility, full_gradient!; energy, inner = default_energy_inner,
                  dissipative = false, model = nothing)

Describe `u′ = G(Lu + ∇E₁(u))` with constant mobility `G` and self-adjoint
`L`. The total energy is `inner(u, Lu)/2 + nonlinear_energy(u)`. The call
`nonlinear_gradient!(out, u)` writes the gradient of the second term in
the given real inner product. It must fill every field and leave `u` alone.
The short form puts the whole energy in that term and takes `L = 0`.

Use skew-adjoint `mobility` for a Hamiltonian system. Set `dissipative = true`
for a negative semidefinite mobility and advance forwards to dissipate
energy. These adjoint and sign conditions are assumptions on the operators,
as in [Celledoni et al. (2012)](@cite:Celledoni2012), Theorem 1.
The default method is [`AverageVectorField`](@ref). Give `step` to [`evolve!`](@ref).

Supply the product `G L` as `combined_linear` for a matrix-free shifted
solve in SAV or AVF. Products of matrices, diagonal rates and two-field
blocks are formed automatically. The IEQ methods only need the actions
of the two factors. They require arrays `potential_density(u)` and
`potential_derivative(u)` of pointwise values of `F` and its real gradient,
with the fields and shapes of `u`. The nonlinear energy must equal
`quad_weight * sum(F)` over all entries. A custom inner product for IEQ
must use that same uniform weight. For example use
`inner = (x,y) -> dx * default_energy_inner(x,y)` and `quad_weight = dx`.
The optional `model` distinguishes equations at restart.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(MatrixLinear([0 1; -1 0]), DiagonalLinear(1),
                         u -> u[1]^4 / 4, (g,u) -> (g[1] = u[1]^3; g[2] = 0));

julia> u = [1.0, 0.0]; evolve!(u, p, 1.0; step = 1/32);

julia> WaveTimeSteppers.energy(p, u) ≈ 0.75
true
```
"""
struct EnergyProblem{G<:LinearPart,L<:LinearPart,E,D,F,P,W,I,C,M} <: AbstractTimeProblem
    mobility::G
    linear::L
    nonlinear_energy::E
    nonlinear_gradient!::D
    potential_density::F
    potential_derivative::P
    quad_weight::W
    inner::I
    dissipative::Bool
    combined_linear::C
    model::M
end

function EnergyProblem(G::LinearPart, L::LinearPart, E, gradient!;
                       potential_density = nothing, potential_derivative = nothing,
                       quad_weight::Real = 1, inner = default_energy_inner, dissipative::Bool = false,
                       combined_linear::Union{Nothing,LinearPart} = nothing, model = nothing)
    isfinite(quad_weight) && quad_weight > 0 || throw(ArgumentError(
        "quad_weight must be positive and finite, for example the grid spacing"))
    (E === nothing || gradient! === nothing) && throw(ArgumentError(
        "give the nonlinear energy and its gradient, using zero functions for a quadratic energy"))
    return EnergyProblem(G, L, E, gradient!, potential_density, potential_derivative,
                         quad_weight, inner, dissipative, combined_linear, model)
end

EnergyProblem(G::LinearPart, gradient!; energy, inner = default_energy_inner,
              dissipative = false, model = nothing) =
    EnergyProblem(G, NoLinear(), energy, gradient!; inner, dissipative, model)

function Base.show(io::IO, p::EnergyProblem)
    print(io, "EnergyProblem with ", p.dissipative ? "dissipative" : "Hamiltonian",
          " mobility ", nameof(typeof(p.mobility)), " and quadratic part ", nameof(typeof(p.linear)))
end

# Compose the adapted factors, so the product is computed in the precision of the state.
_energy_rate(d, i) = i > length(d.rates) ? nothing : d.rates[i]
_energy_multiplier(d, i) = something(_energy_rate(d, i), 0)
function _energy_product(G, L)
    if G isa NoLinear || L isa NoLinear
        return NoLinear()
    elseif G isa OperatorLinear || L isa OperatorLinear
        # The pointwise IEQ elimination can use just the actions of G and L.
        return OperatorLinear((y, x) -> apply_linear!(y, G, apply_linear!(new_state(x), L, x)),
            (y, x, a) -> throw(ArgumentError(
                "give combined_linear = OperatorLinear(apply!, solve!) for G L to solve (I - α G L)y = x")))
    elseif G isa MatrixLinear && L isa MatrixLinear
        return MatrixLinear(G.matrix * L.matrix)
    elseif G isa MatrixLinear && L isa DiagonalLinear
        d = _energy_multiplier(L, 1)
        return MatrixLinear(G.matrix .* (d isa Number ? d : reshape(d, 1, :)))
    elseif G isa DiagonalLinear && L isa MatrixLinear
        d = _energy_multiplier(G, 1)
        return MatrixLinear((d isa Number ? d : vec(d)) .* L.matrix)
    elseif G isa DiagonalLinear && L isa DiagonalLinear
        return DiagonalLinear(map(G.rates, L.rates) do g, l
            g === nothing || l === nothing ? nothing : g .* l
        end...)
    elseif G isa PairLinear && L isa PairLinear
        return PairLinear(G.a .* L.a .+ G.b .* L.c, G.a .* L.b .+ G.b .* L.d,
                          G.c .* L.a .+ G.d .* L.c, G.c .* L.b .+ G.d .* L.d)
    elseif G isa PairLinear && L isa DiagonalLinear
        a, b = _energy_multiplier(L, 1), _energy_multiplier(L, 2)
        return PairLinear(G.a .* a, G.b .* b, G.c .* a, G.d .* b)
    elseif G isa DiagonalLinear && L isa PairLinear
        a, b = _energy_multiplier(G, 1), _energy_multiplier(G, 2)
        return PairLinear(a .* L.a, a .* L.b, b .* L.c, b .* L.d)
    end
    throw(ArgumentError("supply combined_linear for the product of mobility and linear"))
end

mutable struct EnergyGradient{F}
    const f!::F
    evaluations::Int
end
function (g::EnergyGradient)(out, u)
    g.evaluations += 1
    g.f!(out, u)
    return out
end
problem_evaluations(p::EnergyProblem) =
    p.nonlinear_gradient! isa EnergyGradient ? p.nonlinear_gradient!.evaluations : 0
problem_model(p::EnergyProblem) = p.model
problem_linear(p::EnergyProblem) = p.combined_linear === nothing ?
    _energy_product(p.mobility, p.linear) : p.combined_linear
default_method(::EnergyProblem) = AverageVectorField()
_energy_adapt(L, u) = L isa NoLinear ? L : adapt_linear(L, u)
function adapt_problem(p::EnergyProblem, u)
    G, L = _energy_adapt(p.mobility, u), _energy_adapt(p.linear, u)
    GL = p.combined_linear === nothing ? _energy_product(G, L) : _energy_adapt(p.combined_linear, u)
    # The shared stepper expects one rate per field even for a zero evolution
    # operator when it checks a method that uses rotations.
    GL isa NoLinear && (GL = adapt_linear(GL, u))
    g = p.nonlinear_gradient!
    gradient = EnergyGradient(g isa EnergyGradient ? g.f! : g, 0)
    return EnergyProblem(G, L, p.nonlinear_energy, gradient, p.potential_density,
                         p.potential_derivative, real_type(u)(p.quad_weight), p.inner,
                         p.dissipative, GL, p.model)
end

_energy_quadratic(p, u, work) = p.inner(u, apply_linear!(work, p.linear, u)) / 2
function problem_energy(p::EnergyProblem)
    return function (u)
        p.linear isa NoLinear && return p.nonlinear_energy(u)
        L = p.nonlinear_gradient! isa EnergyGradient ? p.linear : adapt_linear(p.linear, u)
        return p.inner(u, apply_linear!(new_state(u), L, u)) / 2 + p.nonlinear_energy(u)
    end
end

"""
    EnergyStableMethod

The family of fixed-step methods for [`EnergyProblem`](@ref). The average
vector field integrates the gradient along a chord, as in
[Celledoni et al. (2012)](@cite:Celledoni2012). The other methods advance
a quadratic energy with auxiliary variables, as in
[Shen et al. (2018)](@cite:Shen2018). The two-step formulas dissipate
a history-dependent energy even on Hamiltonian problems.

```jldoctest
julia> using WaveTimeSteppers

julia> SAVCN() isa EnergyStableMethod
true
```
"""
abstract type EnergyStableMethod <: TimeMethod end
needs_rotation(::EnergyStableMethod) = false
allows_relaxation(::EnergyStableMethod) = false
allows_noise(::EnergyStableMethod) = false
method_order(::EnergyStableMethod) = 2
has_error_estimate(::EnergyStableMethod) = false

function _energy_shift(c::Real)
    isfinite(c) || throw(ArgumentError("choose a finite energy shift C0"))
    return c
end

"""
    SAVCN(; C0 = 1.0)

Advance a scalar auxiliary variable `r` by the second-order Crank–Nicolson
scheme of [Shen et al. (2018)](@cite:Shen2018), equations (4.5).
The initial value is `√(E₁(u) + C0)`. Choose the shift so that the radicand
stays positive at the extrapolated midpoint too. The first predictor takes
an explicit Euler half-step. Each step uses two solves with `I − h G L/2`.
A skew-adjoint mobility conserves `inner(u, Lu)/2 + r² − C0`, up to solve
and rounding errors. A dissipative mobility makes it nonincreasing for
positive steps. The scalar can depart from its defining square root.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(DiagonalLinear(-im), (g,u) -> (g .= abs2.(u) .* u);
                         energy = u -> sum(abs2, abs2.(u))/4);

julia> u = ComplexF64[1]; s = TimeStepper(p, u; method = SAVCN());

julia> step!(u, s, 0.5); modified_energy(s) ≈ 0.25
true
```
"""
struct SAVCN{T<:Real} <: EnergyStableMethod
    C0::T
    SAVCN(; C0 = 1.0) = new{typeof(C0)}(_energy_shift(C0))
end

"""
    SAVBDF2(; C0 = 1.0)

Start with [`SAVCN`](@ref) and apply the second-order backward difference
to both the state and the scalar. The extrapolation `2uⁿ − uⁿ⁻¹` predicts
the next state. Each step after startup uses two solves with `I − 2h G L/3`.
For nonnegative `L` and dissipative mobility the two-level energy of
[Shen et al. (2018)](@cite:Shen2018), Theorem 3.1, decreases or stays
constant at any fixed positive step. Even for skew mobility there is a
loss from second differences. A change of step length restarts with CN.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(DiagonalLinear(-1), DiagonalLinear(10), u -> 0.0,
                         (g,u) -> fill!(g, 0); dissipative = true);

julia> u = [1.0]; r = evolve!(u, p, 1.0; step = 0.1, method = SAVBDF2());

julia> abs(u[1]) < 0.01
true
```
"""
struct SAVBDF2{T<:Real} <: EnergyStableMethod
    C0::T
    SAVBDF2(; C0 = 1.0) = new{typeof(C0)}(_energy_shift(C0))
end

"""
    RelaxedSAV(; base = :cn, C0 = 1.0)

Follow [`SAVCN`](@ref) or, with `base = :bdf2`, [`SAVBDF2`](@ref).
Move the trial scalar towards `√(E₁(u) + C0)` as far as the energy law
permits. This version of the relaxation of
[Jiang, Zhang and Zhao (2022)](@cite:Jiang2022),
Section 3.1, uses the full available decrease of the modified energy of
[Shen et al. (2018)](@cite:Shen2018) on dissipative steps. It projects
onto a scalar interval. With skew mobility the correction must leave the
quadratic energy unchanged, so the trial scalar can already be optimal.
An exact match with the square root is not guaranteed.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(DiagonalLinear(-1), (g,u) -> (g .= u.^3);
                         energy = u -> sum(x -> x^4, u)/4, dissipative = true);

julia> u = [1.0]; s = TimeStepper(p, u; method = RelaxedSAV());

julia> step!(u, s, 0.1); sav_variable(s) ≈ sqrt(1 + u[1]^4/4)
true
```
"""
struct RelaxedSAV{T<:Real} <: EnergyStableMethod
    base::Symbol
    C0::T
    function RelaxedSAV(; base = :cn, C0 = 1.0)
        base in (:cn, :bdf2) || throw(ArgumentError("choose base = :cn or :bdf2 for RelaxedSAV"))
        return new{typeof(C0)}(base, _energy_shift(C0))
    end
end

"""
    IEQCN(; C0 = 1.0)

Advance the pointwise auxiliary field `q = √(F + C0)` with the
Crank–Nicolson form of invariant energy quadratization. The pointwise
chain rule of [Shen et al. (2018)](@cite:Shen2018), equation (2.4),
and the midpoint elimination of [Yang (2016)](@cite:Yang2016a),
Section 3.3, give a linear system with variable coefficients. Here the
coefficient is evaluated at an extrapolated state. Supply both potential
functions and keep every shifted density positive. For complex fields
the chain rule takes the real part of the conjugate product.

The modified energy is the quadratic part plus
`quad_weight * sum(q.^2 .- C0)`. The method conserves this sum for skew
mobility and dissipates it for negative semidefinite mobility, to linear
solve accuracy. Matrix-free systems use restarted GMRES as in
[Saad and Schultz (1986)](@cite:Saad1986), Algorithm 4.

```jldoctest
julia> using WaveTimeSteppers

julia> F(u) = u.^4 ./ 4;

julia> p = EnergyProblem(DiagonalLinear(-1), NoLinear(), u -> sum(F(u)),
                         (g,u) -> (g .= u.^3); potential_density = F,
                         potential_derivative = u -> u.^3, dissipative = true);

julia> u = [1.0]; s = TimeStepper(p, u; method = IEQCN());

julia> step!(u, s, 1.0); modified_energy(s) < 0.25
true
```
"""
struct IEQCN{T<:Real} <: EnergyStableMethod
    C0::T
    IEQCN(; C0 = 1.0) = new{typeof(C0)}(_energy_shift(C0))
end

"""
    IEQBDF2(; C0 = 1.0)

Start with [`IEQCN`](@ref), then take second-order backward differences
of the state and pointwise auxiliary field. The two-level energy uses
the identity in [Shen et al. (2018)](@cite:Shen2018), equation (3.5).
See also [Yang (2016)](@cite:Yang2016a),
equations (3.58) to (3.77). For nonnegative `L` the additional loss
from second differences damps fast modes even on a Hamiltonian problem.
The two-level inequality applies after startup on each run of equal
positive steps. The pointwise shift and callbacks are as for [`IEQCN`](@ref).

```jldoctest
julia> using WaveTimeSteppers

julia> F(u) = u.^4 ./ 4;

julia> p = EnergyProblem(DiagonalLinear(-1), NoLinear(), u -> sum(F(u)),
                         (g,u) -> (g .= u.^3); potential_density = F,
                         potential_derivative = u -> u.^3, dissipative = true);

julia> u = [1.0]; evolve!(u, p, 0.5; method = IEQBDF2(), step = 1/32);

julia> isapprox(u[1], inv(sqrt(2)); atol = 0.002)
true
```
"""
struct IEQBDF2{T<:Real} <: EnergyStableMethod
    C0::T
    IEQBDF2(; C0 = 1.0) = new{typeof(C0)}(_energy_shift(C0))
end

"""
    AverageVectorField(; quad_order = 4, tol = nothing, maxiter = 30, jacobian = nothing)

Average the gradient along the straight segment between consecutive states.
The method originates with [Quispel and McLaren (2008)](@cite:Quispel2008).
The symmetric second-order formula used here is equation (16) of
[Celledoni et al. (2012)](@cite:Celledoni2012) and uses the original energy.
The linear gradient is integrated analytically.
The Gauss–Legendre rule with `quad_order` points integrates the remaining
gradient exactly for polynomial energies of degree `⩽ 2 * quad_order`.
In that case the original energy is conserved or dissipated to solve and
rounding accuracy. For other energies the quadrature error also enters
the balance. Reversibility requires solving on the same branch.

The iteration for the increment uses the inverse of `I − h G L/2`.
If convergence slows, a dense Newton solve with numerical derivatives
takes over. Supply `jacobian(u)` returning the matrix of the **nonlinear
gradient** to use Newton from the start. An in-place `jacobian(J, u)`
is also accepted. Coordinates follow the fields in order and use column
order within each field, with real and imaginary parts interleaved.
The tolerance bounds the largest preconditioned residual relative to
the larger of the state size and the increment size. It defaults
to four times the machine epsilon of the state. Shorten the step if the
iteration fails to converge in `maxiter` iterations.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(MatrixLinear([0 1; -1 0]),
                         (g,u) -> (g[1] = sin(u[1]); g[2] = u[2]);
                         energy = u -> u[2]^2/2 - cos(u[1]));

julia> u = [1.0, 0.0]; s = TimeStepper(p, u; method = AverageVectorField());

julia> step!(u, s, 0.1); step!(u, s, -0.1); u ≈ [1.0, 0.0]
true
```
"""
struct AverageVectorField{T,J} <: EnergyStableMethod
    quad_order::Int
    tol::T
    maxiter::Int
    jacobian::J
    function AverageVectorField(; quad_order::Integer = 4, tol = nothing,
                                maxiter::Integer = 30, jacobian = nothing)
        quad_order > 0 || throw(ArgumentError("choose a positive quad_order, for example 4"))
        maxiter > 0 || throw(ArgumentError("choose a positive maxiter, for example 30"))
        tol === nothing || (tol isa Real && isfinite(tol) && tol > 0) ||
            throw(ArgumentError("choose a positive finite tol or use tol = nothing"))
        return new{typeof(tol),typeof(jacobian)}(quad_order, tol, maxiter, jacobian)
    end
end
is_time_symmetric(::AverageVectorField) = true

Base.show(io::IO, m::SAVCN) = print(io, "SAVCN(; C0 = ", repr(m.C0), ")")
Base.show(io::IO, m::SAVBDF2) = print(io, "SAVBDF2(; C0 = ", repr(m.C0), ")")
Base.show(io::IO, m::IEQCN) = print(io, "IEQCN(; C0 = ", repr(m.C0), ")")
Base.show(io::IO, m::IEQBDF2) = print(io, "IEQBDF2(; C0 = ", repr(m.C0), ")")
Base.show(io::IO, m::RelaxedSAV) =
    print(io, "RelaxedSAV(; base = ", repr(m.base), ", C0 = ", repr(m.C0), ")")
function Base.show(io::IO, m::AverageVectorField)
    print(io, "AverageVectorField(; quad_order = ", m.quad_order,
          ", tol = ", repr(m.tol), ", maxiter = ", m.maxiter,
          ", jacobian = ", repr(m.jacobian), ")")
end

const ScalarAuxiliary = Union{SAVCN,SAVBDF2,RelaxedSAV}
const FieldAuxiliary = Union{IEQCN,IEQBDF2}
const AuxiliaryMethod = Union{ScalarAuxiliary,FieldAuxiliary}
_energy_bdf(m) = m isa Union{SAVBDF2,IEQBDF2} || (m isa RelaxedSAV && m.base === :bdf2)

make_kernel(m::EnergyStableMethod, p::AbstractTimeProblem, u) = throw(ArgumentError(
    "$(nameof(typeof(m))) needs an EnergyProblem with a mobility and an energy gradient"))
make_kernel(::Union{LawsonMethod,ExponentialMethod,LawsonAdamsBashforth}, ::EnergyProblem, u) =
    throw(ArgumentError("use an energy method such as AverageVectorField() for an EnergyProblem"))

abstract type EnergyStages end
error_order(::EnergyStages) = 0

function probe_problem!(u, s::TimeStepper{T}, k::EnergyStages) where {T}
    finite_state(u) || throw(ArgumentError("give a finite initial state to the energy method"))
    # Probe a copy. A callback that mutates its argument must not corrupt the caller's state.
    copy_state!(s.scratch, u)
    each_field(x -> fill!(x, T(NaN)), s.trial)
    s.problem.nonlinear_gradient!(s.trial, s.scratch)
    same_state(s.scratch, u) || throw(ArgumentError(
        "the energy gradient changed its input, write only into the first argument"))
    finite_state(s.trial) || throw(ArgumentError(
        "the energy gradient left missing or nonfinite values, fill every entry of its first argument"))
    if k isa AuxiliaryStages && (!k.valid || !same_state(u, k.previous))
        _initialize_auxiliary!(k, s.problem, u)
    end
    return nothing
end

function _energy_root(x, c::T) where {T}
    x isa Real || throw(ArgumentError("the energy or potential density must be real, even for complex waves"))
    a = T(x) + c
    isfinite(a) && a > 0 || throw(DomainError(a,
        "the shifted energy E₁(u) + C0 or density F(u) + C0 must be finite and positive, check the data or increase C0"))
    return sqrt(a)
end

function _potential_fields(f, u)
    a = f(u)
    same_grid(a, u) || throw(DimensionMismatch(
        "the potential callback must return one value per entry, with the same fields and sizes as the state"))
    return components(a)
end

function _auxiliary!(q::Tuple, p, u, c)
    map(q, _potential_fields(p.potential_density, u)) do z, d
        z .= _energy_root.(d, c)
    end
    return q
end
_auxiliary!(r::Real, p, u, c) = _energy_root(p.nonlinear_energy(u), c)

# The three auxiliary buffers are rotated only on acceptance. During a sample
# the left endpoint still owns the previous auxiliary value.
mutable struct AuxiliaryStages{T,M,S,A,B} <: EnergyStages
    const method::M
    const shift::T
    const previous::S
    const predictor::S
    const origin::S
    const coefficient::S
    const force::S
    const rhs::S
    const response::S
    const solver::B
    past::A
    current::A
    proposed::A
    step::T
    valid::Bool
end

function make_kernel(m::AuxiliaryMethod, p::EnergyProblem, u)
    T = real_type(u)
    c = _energy_shift(T(m.C0))
    if m isa FieldAuxiliary
        (p.potential_density === nothing || p.potential_derivative === nothing) &&
            throw(ArgumentError("IEQ needs both potential_density and potential_derivative in EnergyProblem"))
        aux() = map(x -> similar(x, T), components(u))
        a, b, d = aux(), aux(), aux()
        solver = _ieq_solver(p, u, T)
    else
        a = b = d = zero(T)
        solver = ShiftedCache(T)
    end
    k = AuxiliaryStages(m, c, new_state(u), new_state(u), new_state(u), new_state(u),
                        new_state(u), new_state(u), new_state(u), solver, a, b, d, zero(T), false)
    _initialize_auxiliary!(k, p, u)
    return k
end

function _initialize_auxiliary!(k, p, u)
    k.current = _auxiliary!(k.current, p, u, k.shift)
    copy_state!(k.previous, u)
    k.valid = true
    k.step = zero(k.step)
    return nothing
end
forget!(k::AuxiliaryStages) = (k.valid = false; k.step = zero(k.step); nothing)
function accept!(k::AuxiliaryStages, L, u, v, h, reusable)
    copy_state!(k.previous, u)
    k.past, k.current, k.proposed = k.current, k.proposed, k.past
    k.step = h
    return nothing
end

function memory(k::AuxiliaryStages)
    iszero(k.step) && return nothing
    return (previous = duplicate(k.previous), past = deepcopy(k.past),
            current = deepcopy(k.current), step = k.step)
end
function remember!(k::AuxiliaryStages, m::NamedTuple)
    copy_state!(k.previous, m.previous)
    k.past, k.current = deepcopy(m.past), deepcopy(m.current)
    k.step, k.valid = m.step, true
    return nothing
end

function _auxiliary_state(s)
    k = s.kernel
    k isa AuxiliaryStages || throw(ArgumentError("choose an SAV or IEQ method for an auxiliary energy"))
    u = s.started ? s.right : k.previous
    k.valid || _initialize_auxiliary!(k, s.problem, u)
    return k, u
end

"""
    sav_variable(stepper)

Return the scalar at the last accepted state, or its initial square root
before the first step. Compare it with the auxiliary variable defined by
[Hou and Qiao (2023)](@cite:Hou2023), equation (2.1), to measure the
departure from the original energy.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(DiagonalLinear(-1), (g,u) -> (g .= u.^3);
                         energy = u -> sum(x -> x^4, u)/4, dissipative = true);

julia> s = TimeStepper(p, [2.0]; method = SAVCN(C0 = 5));

julia> sav_variable(s)
3.0
```
"""
function sav_variable(s::TimeStepper)
    k, _ = _auxiliary_state(s)
    k.method isa ScalarAuxiliary || throw(ArgumentError("choose an SAV method for a scalar auxiliary variable"))
    return k.current
end

"""
    modified_energy(stepper; history = true)

Evaluate the auxiliary energy at the accepted state. For SAV it is
`E(u,r) = inner(u,Lu)/2 + r² − C0`. For IEQ replace `r² − C0` by the
weighted sum of `q² − C0`. The first expression generalizes the scalar
energy in [Sun and Zhang (2020)](@cite:Sun2020a), equation (3.211).

After the CN start of a BDF2 run the default is the mean of `E(u,r)`
and `E(2u − v, 2r − s)`, where `(v,s)` is the previous pair. Compare
this quantity from the first step onwards, as in the two-level law of
[Shen et al. (2018)](@cite:Shen2018), equation (3.4). Use `history = false`
to inspect the single-state energy, including across the first step.

```jldoctest
julia> using WaveTimeSteppers

julia> p = EnergyProblem(DiagonalLinear(-im), DiagonalLinear(1), u -> 0.0,
                         (g,u) -> fill!(g, 0));

julia> u = ComplexF64[1]; s = TimeStepper(p, u; method = SAVCN());

julia> step!(u, s, 1.0); modified_energy(s) ≈ 0.5
true
```
"""
function modified_energy(s::TimeStepper; history::Bool = true)
    k, u = _auxiliary_state(s)
    pair = history && _energy_bdf(k.method) && !iszero(k.step)
    return _auxiliary_energy(k, s.problem, u, k.current, k.previous, k.past, pair)
end

_aux_square(r::Real, s, p, c, pair) = (pair ? (r^2 + (2r - s)^2) / 2 : r^2) - c
function _aux_square(q::Tuple, old, p, c, pair)
    total = zero(c)
    for (z, v) in zip(q, old)
        for j in eachindex(z, v)
            total += pair ? (z[j]^2 + (2z[j] - v[j])^2) / 2 - c : z[j]^2 - c
        end
    end
    return p.quad_weight * total
end
function _auxiliary_energy(k, p, u, r, v, s, pair)
    e = _energy_quadratic(p, u, k.force)
    if pair
        each_field((x, a, b) -> (x .= 2 .* a .- b), k.predictor, u, v)
        e = (e + _energy_quadratic(p, k.predictor, k.force)) / 2
    end
    return e + _aux_square(r, s, p, k.shift, pair)
end

# Write both formulas as δ = τ G μ with δ measured from an origin x.
# For CN, x = u, τ = h and θ = 1/2. For BDF2, x = (4u − v)/3,
# τ = 2h/3 and θ = 1. The linear gradient is evaluated at x + θδ.
@inline _bdf_origin(a, b) = a + (a - b) / 3
function trial!(out, err, k::AuxiliaryStages, p::EnergyProblem, u, t, h, keep::Bool)
    k.valid || _initialize_auxiliary!(k, p, u)
    equal = keep && h == k.step
    bdf = equal && _energy_bdf(k.method)
    θ, τ = bdf ? (one(h), 2h / 3) : (one(h) / 2, h)
    if equal
        each_field(k.predictor, u, k.previous) do z, a, b
            z .= a .+ θ .* (a .- b)
        end
    else
        p.nonlinear_gradient!(k.force, u)
        apply_linear!(k.rhs, p.linear, u)
        add_state!(k.force, one(h), k.rhs)
        apply_linear!(k.rhs, p.mobility, k.force)
        add_state!(copy_state!(k.predictor, u), h / 2, k.rhs)
    end
    if bdf
        each_field((x, a, b) -> (x .= _bdf_origin.(a, b)), k.origin, u, k.previous)
    else
        copy_state!(k.origin, u)
    end
    # Interior samples start at the left endpoint and use a fresh CN predictor.
    r = keep ? k.current : k.past
    _auxiliary_step!(out, k, p, u, r, bdf, θ, τ)
    return out
end

function _auxiliary_step!(out, k, p, u, r::Real, bdf, θ, τ)
    x, b, y = k.origin, k.coefficient, k.response
    z = bdf ? _bdf_origin(r, k.past) : r
    root = _energy_root(p.nonlinear_energy(k.predictor), k.shift)
    p.nonlinear_gradient!(b, k.predictor)
    each_field(a -> (a ./= root), b)

    # The increment is X + θ ρ Y, where ρ = inner(b, δ)/2. Both solves
    # share the same shifted matrix. Only the scalar ρ remains unknown.
    α = τ * θ
    apply_linear!(k.force, p.linear, x)
    add_state!(k.force, z, b)
    apply_linear!(k.rhs, p.mobility, k.force)
    solve_shifted!(out, p.combined_linear, α, k.rhs; cache = k.solver)
    apply_linear!(k.rhs, p.mobility, b)
    solve_shifted!(y, p.combined_linear, α, k.rhs; cache = k.solver)
    denom = 2 - α * p.inner(b, y)
    isfinite(denom) && !iszero(denom) || throw(DomainError(denom,
        "singular scalar SAV update, check the mobility and quadratic energy or shorten the step"))
    ρ = τ * p.inner(b, out) / denom
    each_field((v, a, w) -> (v .= a .+ τ .* (v .+ (θ * ρ) .* w)), out, x, y)
    raw = z + ρ
    k.proposed = k.method isa RelaxedSAV ? _relax_scalar(k, p, u, out, r, raw, bdf) : raw
    isfinite(k.proposed) || throw(DomainError(k.proposed,
        "the SAV scalar is nonfinite, check the gradient or shorten the step"))
    return nothing
end

function _relax_scalar(k, p, u, v, r, raw, bdf)
    target = _energy_root(p.nonlinear_energy(v), k.shift)
    # At a fixed v the scalar contribution is a (s − c)² plus a constant.
    # Completing the square avoids subtracting almost equal quadratic roots.
    c = bdf ? 2r / 5 : zero(r)
    if !p.dissipative
        mirror = 2c - raw
        return min(raw, target) <= mirror <= max(raw, target) ? mirror : raw
    end
    before = _auxiliary_energy(k, p, u, r, k.previous, k.past, bdf)
    after = _auxiliary_energy(k, p, v, raw, u, r, bdf)
    budget = max(zero(r), before - after)
    radius = sqrt((raw - c)^2 + (bdf ? 2budget / 5 : budget))
    return clamp(target, min(raw, c - radius), max(raw, c + radius))
end

# A real coordinate for each real entry, two for each complex entry.
# In particular a nonlinear Schrödinger gradient is generally not holomorphic.
_energy_dimension(u) = sum(a -> length(a) * (eltype(a) <: Real ? 1 : 2), components(u))
function _pack_energy!(v, u)
    i = 0
    for a in components(u), z in a
        v[i += 1] = real(z)
        eltype(a) <: Real || (v[i += 1] = imag(z))
    end
    return v
end
function _unpack_energy!(u, v)
    i = 0
    for a in components(u), j in eachindex(a)
        x = v[i += 1]
        a[j] = eltype(a) <: Real ? x : complex(x, v[i += 1])
    end
    return u
end

# Pointwise quadratization. The gradient contribution from q is 2Hq, where
# H = F′/(2√(F+C0)). The change in q is Re(conj(H) δ) in each entry.
_ieq_scale(p) = p.inner === default_energy_inner ? 2p.quad_weight : 2one(p.quad_weight)
@inline _ieq_change(b, x) = real(conj(b) * x)
function _auxiliary_step!(out, k, p, u, q::Tuple, bdf, θ, τ)
    x, b = k.origin, k.coefficient
    d = _potential_fields(p.potential_density, k.predictor)
    g = _potential_fields(p.potential_derivative, k.predictor)
    p.nonlinear_gradient!.evaluations += 1
    map(components(b), d, g) do a, f, df
        a .= df ./ (2 .* _energy_root.(f, k.shift))
    end
    finite_state(b) || throw(ArgumentError("the pointwise derivative must give finite values, check potential_derivative"))
    apply_linear!(k.force, p.linear, x)
    scale = _ieq_scale(p)
    map(components(k.force), components(b), k.proposed, q, k.past) do μ, a, z, r, s
        if bdf
            z .= _bdf_origin.(r, s)
        else
            copyto!(z, r)
        end
        μ .+= scale .* a .* z
    end
    apply_linear!(k.rhs, p.mobility, k.force)
    each_field(a -> (a .*= τ), k.rhs)
    _ieq_solve!(out, k.solver, k, p, θ * τ)
    map(k.proposed, components(b), components(out)) do z, a, δ
        z .+= _ieq_change.(a, δ)
    end
    finite_state(k.proposed) || throw(DomainError(τ, "the IEQ field is nonfinite, check the potential or shorten the step"))
    add_state!(out, one(τ), x)
    return nothing
end

struct EnergyDense{T}
    matrix::Matrix{T}
    rhs::Vector{T}
    column::Vector{T}
end
EnergyDense(T, n) = EnergyDense(Matrix{T}(undef, n, n), zeros(T, n), zeros(T, n))

function _energy_solve!(d::EnergyDense)
    factor = lu!(d.matrix; check = false)
    issuccess(factor) || throw(ArgumentError("singular energy step, check the gradient and shorten the step"))
    return ldiv!(factor, d.rhs)
end

function _ieq_solver(p, u, T)
    G, L = p.mobility, p.linear
    if G isa Union{NoLinear,DiagonalLinear} && L isa Union{NoLinear,DiagonalLinear}
        return nothing
    end
    n = _energy_dimension(u)
    if G isa OperatorLinear || L isa OperatorLinear || G isa PairLinear || L isa PairLinear
        return EnergyGMRES(T, n)
    end
    return EnergyDense(T, n)
end

# For diagonal operators the real rank-one update can be solved at each
# grid point, including the two real coordinates of a complex number.
@inline function _ieq_point(rhs, g, l, b, α, scale)
    if rhs isa Real
        denom = one(α) - α * g * (l + scale * b^2)
        iszero(denom) && throw(DomainError(α, "singular IEQ step, check the quadratic part or shorten the step"))
        return rhs / denom
    end
    a = one(α) - α * g * l
    x = rhs / a
    y = α * scale * g * b / a
    return x + y * (_ieq_change(b, x) / (one(α) - _ieq_change(b, y)))
end
_energy_multiplier(::NoLinear, i) = 0
function _ieq_solve!(out, ::Nothing, k, p, α)
    scale = _ieq_scale(p)
    for (i, (x, r, b)) in enumerate(zip(components(out), components(k.rhs), components(k.coefficient)))
        g, l = _energy_multiplier(p.mobility, i), _energy_multiplier(p.linear, i)
        x .= _ieq_point.(r, g, l, b, α, scale)
    end
    return out
end

# Apply I − α G (L + 2 H H*) in real coordinates, without forming a product
# of matrices. The adjoint here is pointwise and real.
function _ieq_action!(y, v, k, p, α)
    _unpack_energy!(k.predictor, v)
    apply_linear!(k.force, p.linear, k.predictor)
    scale = _ieq_scale(p)
    each_field(k.force, k.coefficient, k.predictor) do a, b, x
        a .+= scale .* b .* _ieq_change.(b, x)
    end
    apply_linear!(k.response, p.mobility, k.force)
    _pack_energy!(y, k.response)
    y .= v .- α .* y
    return y
end

function _ieq_solve!(out, d::EnergyDense, k, p, α)
    fill!(d.column, zero(α))
    for j in eachindex(d.column)
        d.column[j] = one(α)
        _ieq_action!(view(d.matrix, :, j), d.column, k, p, α)
        d.column[j] = zero(α)
    end
    _pack_energy!(d.rhs, k.rhs)
    return _unpack_energy!(out, _energy_solve!(d))
end

# Restarted GMRES with a second orthogonalization pass. Recompute the true
# residual at each restart, including a possible happy breakdown.
struct EnergyGMRES{T}
    basis::Matrix{T}
    hess::Matrix{T}
    cosine::Vector{T}
    sine::Vector{T}
    projected::Vector{T}
    x::Vector{T}
    rhs::Vector{T}
end
function EnergyGMRES(T, n)
    m = min(n, 32)
    return EnergyGMRES(zeros(T, n, m + 1), zeros(T, m + 1, m), zeros(T, m),
                       zeros(T, m), zeros(T, m + 1), zeros(T, n), zeros(T, n))
end

function _ieq_solve!(out, d::EnergyGMRES{T}, k, p, α) where {T}
    V, H, c, s, f, x = d.basis, d.hess, d.cosine, d.sine, d.projected, d.x
    rhs = _pack_energy!(d.rhs, k.rhs)
    fill!(x, zero(T))
    tol = 16eps(T) * norm(rhs)
    v = view(V, :, 1)
    copyto!(v, rhs)
    for cycle in 1:32
        β = norm(v)
        β <= tol && return _unpack_energy!(out, x)
        v ./= β
        fill!(f, zero(T))
        f[1] = β
        m = length(c)
        for j in 1:m
            w = view(V, :, j + 1)
            _ieq_action!(w, view(V, :, j), k, p, α)
            for pass in 1:2, i in 1:j
                vi = view(V, :, i)
                h = dot(vi, w)
                H[i,j] = pass == 1 ? h : H[i,j] + h
                w .-= h .* vi
            end
            h = norm(w)
            for i in 1:j-1
                a, b = H[i,j], H[i+1,j]
                H[i,j], H[i+1,j] = c[i]*a + s[i]*b, c[i]*b - s[i]*a
            end
            r = hypot(H[j,j], h)
            iszero(r) && throw(ArgumentError("GMRES encountered a singular IEQ system, check the operators"))
            c[j], s[j] = H[j,j] / r, h / r
            H[j,j] = r
            f[j], f[j+1] = c[j] * f[j], -s[j] * f[j]
            if abs(f[j+1]) <= tol || iszero(h)
                m = j
                break
            end
            w ./= h
        end
        for j in m:-1:1
            for i in j+1:m
                f[j] -= H[j,i] * f[i]
            end
            f[j] /= H[j,j]
            x .+= f[j] .* view(V, :, j)
        end
        _ieq_action!(v, x, k, p, α)
        v .= rhs .- v
        norm(v) <= tol && return _unpack_energy!(out, x)
    end
    throw(ArgumentError("GMRES failed to solve the IEQ system to working precision, shorten the step or supply matrices"))
end

# The AVF iteration solves for the increment, keeping the (possibly very
# stiff) linear evolution out of the fixed-point iteration.
mutable struct AVFStages{T,M,S,C} <: EnergyStages
    const method::M
    const tol::T
    const nodes::Vector{T}
    const weights::Vector{T}
    const cache::C
    const linear::S
    const point::S
    const gradient::S
    const mean::S
    const rhs::S
    const mapped::S
    const residual::S
    newton::Union{Nothing,EnergyDense{T}}
end

function make_kernel(m::AverageVectorField, p::EnergyProblem, u)
    T = real_type(u)
    nodes, weights = gauss_legendre(T, m.quad_order)
    tol = m.tol === nothing ? 4eps(T) : T(m.tol)
    isfinite(tol) && tol > 0 || throw(ArgumentError("use a positive tol representable in the state precision"))
    return AVFStages(m, tol, nodes, weights, ShiftedCache(T), new_state(u),
                     new_state(u), new_state(u), new_state(u), new_state(u),
                     new_state(u), new_state(u), nothing)
end
accept!(::AVFStages, L, u, v, h, reusable) = nothing
forget!(::AVFStages) = nothing

function _avf_map!(out, k, p, u, δ, h)
    copy_state!(k.mean, k.linear)
    for j in eachindex(k.nodes)
        add_state!(copy_state!(k.point, u), k.nodes[j], δ)
        p.nonlinear_gradient!(k.gradient, k.point)
        add_state!(k.mean, k.weights[j], k.gradient)
    end
    apply_linear!(k.rhs, p.mobility, k.mean)
    each_field(a -> (a .*= h), k.rhs)
    return solve_shifted!(out, p.combined_linear, h / 2, k.rhs; cache = k.cache)
end

function trial!(out, err, k::AVFStages, p::EnergyProblem, u, t, h, keep::Bool)
    apply_linear!(k.linear, p.linear, u)
    zero_state!(out)
    u_scale = largest(u)
    previous = oftype(h, Inf)
    newton = k.method.jacobian !== nothing
    for iteration in 1:(k.method.maxiter + 1)
        _avf_map!(k.mapped, k, p, u, out, h)
        add_state!(copy_state!(k.residual, k.mapped), -one(h), out)
        residual = largest(k.residual)
        isfinite(residual) || break
        scale = max(u_scale, largest(out), largest(k.mapped))
        if residual <= k.tol * scale
            return add_state!(out, one(h), u)
        end
        iteration > k.method.maxiter && break
        # Leave room for Newton at high precision, but avoid dense storage
        # when a large wave field still contracts rapidly.
        newton |= residual >= previous / 2 || iteration >= max(1, k.method.maxiter - 5)
        if newton
            change = _avf_newton!(out, k, p, u, h)
            isfinite(change) || break
            change <= k.tol * max(u_scale, largest(out)) && return add_state!(out, one(h), u)
        else
            copy_state!(out, k.mapped)
        end
        previous = residual
    end
    throw(DomainError(h, "the AverageVectorField iteration did not converge, shorten the step or raise maxiter"))
end

function _avf_newton!(δ, k, p, u, h)
    # Solve (I − DΦ) correction = Φ(δ) − δ. Dense storage is allocated
    # only if needed, so a contracting fixed-point iteration stays linear in size.
    k.newton === nothing && (k.newton = EnergyDense(typeof(h), _energy_dimension(u)))
    d = k.newton
    _avf_derivative!(d, k.method.jacobian, k, p, u, δ, h)
    _pack_energy!(d.rhs, k.residual)
    for j in axes(d.matrix, 2)
        d.matrix[j,j] += one(h)
    end
    _unpack_energy!(k.mapped, _energy_solve!(d))
    change = largest(k.mapped)
    add_state!(δ, one(h), k.mapped)
    return change
end

function _avf_derivative!(d, ::Nothing, k, p, u, δ, h::T) where {T}
    # Central differences of the preconditioned map, with a step balancing
    # second-order truncation and roundoff. Never perturb the caller's state.
    v = _pack_energy!(d.column, δ)
    scale = cbrt(eps(T))
    base_scale = max(largest(u), largest(δ))
    iszero(base_scale) && (base_scale = one(h))
    for j in eachindex(v)
        x = v[j]
        a = scale * max(base_scale, abs(x))
        col = view(d.matrix, :, j)
        v[j] = x - a
        _unpack_energy!(δ, v)
        _avf_map!(k.mapped, k, p, u, δ, h)
        _pack_energy!(col, k.mapped)
        v[j] = x + a
        _unpack_energy!(δ, v)
        _avf_map!(k.mapped, k, p, u, δ, h)
        _pack_energy!(d.rhs, k.mapped)
        col .= (col .- d.rhs) ./ (2a)
        v[j] = x
    end
    _unpack_energy!(δ, v)
    return nothing
end

function _avf_derivative!(d, jacobian, k, p, u, δ, h)
    fill!(d.matrix, zero(h))
    work = applicable(jacobian, k.point) ? nothing : similar(d.matrix)
    for j in eachindex(k.nodes)
        ξ = k.nodes[j]
        add_state!(copy_state!(k.point, u), ξ, δ)
        J = if work === nothing
            jacobian(k.point)
        else
            jacobian(work, k.point)
            work
        end
        J isa AbstractMatrix && size(J) == size(d.matrix) || throw(DimensionMismatch(
            "jacobian must give the nonlinear gradient derivative of size $(size(d.matrix)) in real coordinates"))
        d.matrix .+= (ξ * k.weights[j]) .* J
    end
    for j in axes(d.matrix, 2)
        col = view(d.matrix, :, j)
        _unpack_energy!(k.gradient, col)
        apply_linear!(k.rhs, p.mobility, k.gradient)
        solve_shifted!(k.mapped, p.combined_linear, h / 2, k.rhs; cache = k.cache)
        _pack_energy!(col, k.mapped)
        col .*= -h
    end
    return nothing
end
