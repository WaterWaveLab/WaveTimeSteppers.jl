# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    AbstractTimeProblem

The abstract supertype of all evolution problems integrated by [`WaveTimeSteppers`](@ref),
including [`SemilinearProblem`](@ref) ([Hochbruck and Ostermann (2010)](@cite:Hochbruck2010)),
partitioned and split Hamiltonian problems ([Hairer, Lubich and Wanner (2006)](@cite:Hairer2002)),
multi-symplectic PDEs ([Bridges and Reich (2001)](@cite:Bridges2001)), energy-structured flows
([Shen, Xu and Yang (2019)](@cite:Shen2019)), and Lie-group or Stiefel-manifold equations
([Iserles et al. (2000)](@cite:Iserles2000)).

```jldoctest
julia> using WaveTimeSteppers

julia> SemilinearProblem((r, u, t) -> fill!(r, 0)) isa AbstractTimeProblem
true
```
"""
abstract type AbstractTimeProblem end

"""
    SemilinearProblem(nonlinear!, linear = NoLinear();
                      energy = nothing, noise = nothing, model = nothing)

State the equation

    du/dt = L u + N(u, t),

where `linear` is `L` (see [`DiagonalLinear`](@ref) and [`PairLinear`](@ref))
and `nonlinear!(rate, u, t)` fills every entry of `rate` with `N(u, t)` in the
form of the state. A forcing or a gradual start may depend on the stage time
`t`. Stage times can repeat or go backwards. Time comes in double precision at
least, also for a state in single precision. The state `u` may not be changed by
`nonlinear!`.

`energy`, a function of the state, is the conserved quantity that
[`Relaxation`](@ref) preserves. `noise` adds a random forcing, see
[`WhiteNoise`](@ref). `model` is any value that tells this equation from others,
such as its parameters. A restart keeps it, and [`evolve!`](@ref) then refuses to
continue a run with another equation.

A state is an array, a tuple or a named tuple of arrays, or a type of your own
for which [`components`](@ref) is defined. The arrays of one state must not
overlap in memory. Their numbers are real or complex floating-point numbers of
any precision.

# Example

A pendulum released from rest, `θ″ = −sin θ`, with its energy:

```jldoctest
julia> using WaveTimeSteppers

julia> pendulum = SemilinearProblem(energy = u -> u[2]^2 / 2 - cos(u[1])) do rate, u, t
           rate[1] = u[2]
           rate[2] = -sin(u[1])
       end
SemilinearProblem: du/dt = N(u, t), with an energy
```
"""
struct SemilinearProblem{N,L<:LinearPart,E,W,M} <: AbstractTimeProblem
    nonlinear!::N
    linear::L
    energy::E
    noise::W
    model::M
    function SemilinearProblem(nonlinear!, linear::LinearPart = NoLinear(); energy = nothing, noise = nothing, model = nothing)
        nonlinear! === nothing && throw(ArgumentError(
            "the first argument is the function that fills the rate; for a linear equation let it write zeros, " *
            "(rate, u, t) -> fill!(rate, 0)"))
        noise isa Union{Nothing,WhiteNoise} || throw(ArgumentError(
            "noise is `nothing` or a WhiteNoise (got a $(typeof(noise)))"))
        return new{typeof(nonlinear!),typeof(linear),typeof(energy),typeof(noise),typeof(model)}(
            nonlinear!, linear, energy, noise, model)
    end
end

problem_linear(::AbstractTimeProblem) = NoLinear()
problem_linear(p::SemilinearProblem) = p.linear
problem_noise(::AbstractTimeProblem) = nothing
problem_noise(p::SemilinearProblem) = p.noise
problem_energy(::AbstractTimeProblem) = nothing
problem_energy(p::SemilinearProblem) = p.energy
problem_model(::AbstractTimeProblem) = nothing
problem_model(p::SemilinearProblem) = p.model
problem_evaluations(::AbstractTimeProblem) = 0
problem_evaluations(p::SemilinearProblem) = p.nonlinear!.evaluations

function energy(p::AbstractTimeProblem, u)
    e = problem_energy(p)
    e === nothing && throw(ArgumentError(
        "this problem has no energy; give one with energy = u -> ..."))
    return e(u)
end

function energy(p::SemilinearProblem, u)
    p.energy === nothing && throw(ArgumentError(
        "this problem has no energy; give one with SemilinearProblem(nonlinear!, linear; energy = u -> ...)"))
    return p.energy(u)
end

# The nonlinear term of one run, which counts its evaluations.
mutable struct Counted{F}
    const evaluate!::F
    evaluations::Int
end
function (f::Counted)(rate, u, t)
    f.evaluations += 1
    f.evaluate!(rate, u, t)
    return nothing
end

# The same problem with its linear part and its noise in the number type and the memory of the state.
adapt_problem(p::AbstractTimeProblem, u) = p
adapt_problem(p::SemilinearProblem, u) =
    SemilinearProblem(Counted(p.nonlinear!, 0), adapt_linear(p.linear, u);
                      energy = p.energy, noise = adapt_noise(p.noise, p.linear, u), model = p.model)
