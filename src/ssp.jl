# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    SSPMethod <: TimeMethod

Explicit Runge–Kutta methods that preserve a convex stability bound of
forward Euler. The full right-hand side `L u + N(u, t)` must satisfy that
bound for steps up to `h_FE` at all stage times. Use a fixed positive step
`h ⩽ C h_FE` with the coefficient `C` of the chosen method. The argument
uses convex combinations of Euler steps as in
[Gottlieb, Shu and Tadmor (2001)](@cite:Gottlieb2001), Lemma 2.1, p. 92.

```jldoctest
using WaveTimeSteppers
SSPRK33() isa SSPMethod

# output
true
```
"""
abstract type SSPMethod <: TimeMethod end

"""
    SSPRK22()

Take a second-order step with two explicit stages and SSP coefficient one.
The final state averages the start and two forward Euler steps with
the same step length. See [Shu and Osher (1988)](@cite:Shu1988a),
Eq. (2.15), and [Gottlieb, Shu and Tadmor (2001)](@cite:Gottlieb2001),
Eq. (4.1). The example advances unit decay at the positivity limit.

```jldoctest
using WaveTimeSteppers
u = [1.0]
p = SemilinearProblem((r, u, t) -> (r .= .-u))
step!(u, TimeStepper(p, u; method = SSPRK22()), 1.0)
only(u)

# output
0.5
```
"""
struct SSPRK22 <: SSPMethod end

"""
    SSPRK33()

Take a third-order step with three explicit stages and SSP coefficient one.
The force is sampled at fractions `0, 1, 1/2` of the step. See
[Shu and Osher (1988)](@cite:Shu1988a), Eq. (2.18), and
[Gottlieb, Shu and Tadmor (2001)](@cite:Gottlieb2001), Eq. (4.2).

```jldoctest
using WaveTimeSteppers
u = [0.0]
p = SemilinearProblem((r, u, t) -> fill!(r, t^2))
step!(u, TimeStepper(p, u; method = SSPRK33()), 1.0)
only(u) ≈ 1/3

# output
true
```
"""
struct SSPRK33 <: SSPMethod end

"""
    SSPRK43()

Take a third-order step with four explicit stages and SSP coefficient two.
Each Euler substep lasts `h/2`. After three substeps, mix two parts of
the initial state with one part of the result before the last substep.
See [Spiteri and Ruuth (2002)](@cite:Spiteri2002), preprint Table A.1,
and [Ketcheson (2009)](@cite:Ketcheson2009), Section 6.4, Pseudo-code 2.

```jldoctest
using WaveTimeSteppers
u = [1.0]
p = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(-1))
step!(u, TimeStepper(p, u; method = SSPRK43()), 2.0)
iszero(only(u))

# output
true
```
"""
struct SSPRK43 <: SSPMethod end

"""
    SSPRK104()

Take a fourth-order step with ten explicit stages and SSP coefficient six.
Two groups of five Euler substeps of length `h/6` share one saved
intermediate state. The second group starts at time `t + h/3`.
The weights and stage times follow [Ketcheson (2009)](@cite:Ketcheson2009),
Section 6.4, Eq. (6.20) and Pseudo-code 3.

```jldoctest
using WaveTimeSteppers
u = [0.0]
p = SemilinearProblem((r, u, t) -> fill!(r, t^3))
step!(u, TimeStepper(p, u; method = SSPRK104()), 1.0)
only(u) ≈ 1/4

# output
true
```
"""
struct SSPRK104 <: SSPMethod end

needs_rotation(::SSPMethod) = false
method_order(::SSPRK22) = 2
method_order(::Union{SSPRK33,SSPRK43}) = 3
method_order(::SSPRK104) = 4
has_error_estimate(::SSPMethod) = false

# Apart from the caller's input, the three registers for SSPRK104 are
# the trial state, a rate and the result of the fifth Euler substep.
mutable struct SSPStages{M,R,F,A}
    const method::M
    const rates::R
    const fifth::F
    const work::A
    known::Bool
end

function make_kernel(m::SSPMethod, p::SemilinearProblem, u)
    fifth = m isa SSPRK104 ? new_state(u) : nothing
    work = p.linear isa OperatorLinear ? new_state(u) : nothing
    return SSPStages(m, (new_state(u),), fifth, work, false)
end
make_kernel(m::SSPMethod, p::AbstractTimeProblem, u) = throw(ArgumentError(
    "use $(nameof(typeof(m))) with a SemilinearProblem supplying L and the nonlinear rate"))

error_order(::SSPStages) = 0
method_order(k::SSPStages) = method_order(k.method)
forget!(k::SSPStages) = (k.known = false; nothing)
accept!(k::SSPStages, L, u, v, H, unchanged) = forget!(k)
probe_problem!(u, s::TimeStepper, ::SSPStages) = check_problem!(u, s)

# Retain the initial evaluation made by check_problem! until the first trial.
function start_rate!(k::SSPStages, p, u, t, keep::Bool)
    r = only(k.rates)
    keep && k.known || p.nonlinear!(r, u, t)
    k.known = keep
    return r
end

@inline function ssp_euler!(v, k, p, u, t, h)
    r = start_rate!(k, p, u, t, true)
    k.known = false
    if p.linear isa OperatorLinear
        apply_linear!(k.work, p.linear, u)
        add_state!(r, one(h), k.work)
    else
        add_linear!(r, one(h), p.linear, u)
    end
    each_field((y, x, f) -> (y .= x .+ h .* f), v, u, r)
    return v
end

@inline function ssp_mix!(v, u, a, b)
    each_field((y, x) -> (y .= a .* x .+ b .* y), v, u)
    return v
end

function trial!(v, err, k::SSPStages{SSPRK22}, p::SemilinearProblem, u, t::StepTimes, h, keep::Bool)
    ssp_euler!(v, k, p, u, t.first, h)
    ssp_euler!(v, k, p, v, t.last, h)
    return ssp_mix!(v, u, one(h)/2, one(h)/2)
end

function trial!(v, err, k::SSPStages{SSPRK33}, p::SemilinearProblem, u, t::StepTimes, h, keep::Bool)
    ssp_euler!(v, k, p, u, t.first, h)
    ssp_euler!(v, k, p, v, t.last, h)
    ssp_mix!(v, u, oftype(h, 3)/4, one(h)/4)
    ssp_euler!(v, k, p, v, stage_time(t, one(h)/2, h), h)
    return ssp_mix!(v, u, one(h)/3, oftype(h, 2)/3)
end

function trial!(v, err, k::SSPStages{SSPRK43}, p::SemilinearProblem, u, t::StepTimes, h, keep::Bool)
    mid = stage_time(t, one(h)/2, h)
    ssp_euler!(v, k, p, u, t.first, h/2)
    ssp_euler!(v, k, p, v, mid, h/2)
    ssp_euler!(v, k, p, v, t.last, h/2)
    ssp_mix!(v, u, oftype(h, 2)/3, one(h)/3)
    return ssp_euler!(v, k, p, v, mid, h/2)
end

function trial!(v, err, k::SSPStages{SSPRK104}, p::SemilinearProblem, u, t::StepTimes, h::T, keep::Bool) where {T}
    w = k.fifth
    ssp_euler!(w, k, p, u, t.first, h/6)
    for i in 1:4
        ssp_euler!(w, k, p, w, stage_time(t, T(i)/6, h), h/6)
    end
    # Keep both convex combinations positive, even at the Euler bound.
    each_field((y, x, z) -> (y .= (T(3)/5) .* x .+ (T(2)/5) .* z), v, u, w)
    for i in 2:6
        ssp_euler!(v, k, p, v, stage_time(t, T(i)/6, h), h/6)
    end
    each_field((y, x, z) -> (y .= (one(T)/25) .* x .+ (T(9)/25) .* z .+ (T(3)/5) .* y), v, u, w)
    return v
end
