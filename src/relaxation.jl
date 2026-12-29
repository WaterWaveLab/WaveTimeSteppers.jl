# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    Relaxation(method; frame = :physical)

Keep the energy of the problem constant: after each step of `method` from `u`
to `v`, move along the chord to `u + γ(v − u)`, where the energy is that of
the start, and count the time `γh` for the step ([Ketcheson (2019)](@cite:Ketcheson2019)). The extension to convex invariants is due to [Ranocha et al. (2020)](@cite:Ranocha2020), pp. A614 to A615, while [Ranocha et al. (2020)](@cite:Ranocha2020a), Theorem 2.14, p. 884, proves that `γ` tends to one with short steps and keeps the order of the method. It is
sought within a tenth of one, and a step without such a number is too long. The problem needs its `energy`, and
no linear growth, damping or noise. The energy is kept to its rounding errors, which are
measured when its terms cancel. Near rest the chord can be too short to
correct the energy. A change within rounding error is then allowed in each
step, with a limit on the accumulated change. The equation must conserve
the energy as it is computed on the grid, where products of Fourier series need enough
padding. Every method serves but [`LawsonAdamsBashforth`](@ref), whose steps must
all be equal.

A run of [`evolve!`](@ref) still ends at the time asked, which no step passes, and the
states of `saveat` have the energy of the start: for these the length `h` is corrected
until `γh` is the length wanted, at the cost of a few more steps.

With `frame = :interaction` the chord joins the two states after the linear
motion has been removed. The linear motion is then restored for the time
`γh`. Where this chord does not lead back to the energy, as at an instant when
the linear and the nonlinear parts exchange none, the physical chord serves.

# Example

```jldoctest
julia> using WaveTimeSteppers

julia> turn!(rate, u, t) = (rate[1] = -u[2]; rate[2] = u[1]);

julia> rotation = SemilinearProblem(turn!; energy = u -> sum(abs2, u));

julia> u = [1.0, 0.0];

julia> run = evolve!(u, rotation, 100.0; step = 0.2,
                     method = Relaxation(LawsonRK4()));

julia> run.time, isapprox(sum(abs2, u), 1; atol = 1e-14)
(100.0, true)
```
"""
struct Relaxation{M<:TimeMethod}
    method::M
    frame::Symbol
    function Relaxation(method::TimeMethod; frame::Symbol = :physical)
        method isa LawsonAdamsBashforth && throw(ArgumentError(
            "Relaxation changes the length of each step, and LawsonAdamsBashforth needs equal steps; choose a Runge–Kutta method such as LawsonRK4()"))
        allows_relaxation(method) || throw(ArgumentError(
            "Relaxation changes the length of each step, which $(nameof(typeof(method))) does not support; choose a one-step method"))
        frame in (:physical, :interaction) || throw(ArgumentError("the frame is :physical or :interaction (got :$frame)"))
        return new{typeof(method)}(method, frame)
    end
end
Relaxation(method; kwargs...) = throw(ArgumentError("Relaxation takes a time-stepping method such as LawsonDP54() (got $method)"))
method_order(m::Relaxation) = method_order(m.method)
has_error_estimate(m::Relaxation) = has_error_estimate(m.method)

# The length of the step just tried from u at the time t, once its result has the energy of the start, or
# NaN when no such state is found, and whether the result is still that of the method. With `land = true`
# the trial is repeated until the length is h itself; `keep` is that of `trial!`; `short` tells that the step
# is much shorter than the one proposed, which failed.
settle!(s, method, u, t, h; land, keep = true, short = false) = h, true

function settle!(s, method::Relaxation, u, t, h::T; land, keep = true, short = false) where {T}
    γ = relax!(s, method, u, h, short)
    land || return γ * h, isone(γ)
    gap = abs(γ * h - h)
    while 4 * eps(abs(h)) < gap
        trial = h / γ
        trial!(s.trial, nothing, s.kernel, s.problem, u, StepTimes(t.first, t.first + trial), trial, keep)
        γ = relax!(s, method, u, trial, short)
        before, gap = gap, abs(γ * trial - h)
        gap < before / 2 || break          # the rounding errors of the energy are reached
    end
    gap <= sqrt(eps(T)) * abs(h) && return h, isone(γ)
    # Over a very short step the energy changes by its rounding error alone, which must not move the state.
    trial!(s.trial, nothing, s.kernel, s.problem, u, t, h, keep)
    return rests(s, u, T(energy(s.problem, s.trial)) - s.energy) ? h : T(NaN), true
end

# The factor γ of the step just tried, with the relaxed state in `s.trial`, or NaN when none is found.
function relax!(s, method::Relaxation, u, h::T, short) where {T}
    isfinite(s.energy) || (s.energy = T(energy(s.problem, u)))
    r = T(energy(s.problem, s.trial)) - s.energy
    abs(r) <= energy_tolerance(s) && return one(T)
    γ = T(NaN)
    if method.frame === :interaction && s.rotation !== nothing && has_linear(problem_linear(s.problem))
        rotate!(s.trial, s.rotation, problem_linear(s.problem), -h)
        γ = relax_along!(s, u, r, γ -> rotate!(s.scratch, s.rotation, problem_linear(s.problem), γ * h))
        isnan(γ) && rotate!(s.trial, s.rotation, problem_linear(s.problem), h)
    end
    isnan(γ) && (γ = relax_along!(s, u, r, γ -> nothing))
    return isnan(γ) && !short && rests(s, u, r) ? one(T) : γ
end

# The rounding error of the energy, at least that of its value. It is larger when the energy is a difference
# of large terms: the search below then finds it, and it is kept.
energy_tolerance(s) = max(4 * eps(typeof(s.energy)) * abs(s.energy), s.energy_rounding)

# Move the trial along the chord from u, with the linear motion added by `motion!`, to the energy of the start.
function relax_along!(s, u, r::T, motion!) where {T}
    function residual(γ)
        each_field((x, a, b) -> (x .= a .+ γ .* (b .- a)), s.scratch, u, s.trial)
        motion!(γ)
        return T(energy(s.problem, s.scratch)) - s.energy
    end
    γ, left = chord_root(residual, r, energy_tolerance(s))
    isnan(γ) && return γ
    s.energy_rounding = max(s.energy_rounding, left)
    copy_state!(s.trial, s.scratch)
    return γ
end

# A state at rest has no chord to move along. Its step is accepted when it changed the energy by a rounding error only: the
# one of its value or, near a minimum of energy zero, what the rounding errors of the state amount to. This is not asked of
# a step much shorter than the one proposed, since every energy is nearly constant over a very short one. All these errors
# together stay below half the digits of the energy, which a loss of energy in every step soon exceeds.
function rests(s, u, r::T) where {T}
    along(γ) = (each_field((x, a, b) -> (x .= a .+ γ .* (b .- a)), s.scratch, u, s.trial); T(energy(s.problem, s.scratch)))
    start = T(energy(s.problem, u))
    each_field((x, a, b) -> (x .= b .- a), s.scratch, u, s.trial)
    moved = largest(s.scratch)
    iszero(moved) && return true
    σ = 4 * eps(T) * largest(u) / moved
    noise = max(4 * eps(T) * abs(s.energy), rounding_noise(along, one(T)), abs((along(σ) - start) + (along(-σ) - start)) / 2)
    return abs(r + s.energy - start) <= 4 * noise && abs(r) <= noise / sqrt(eps(T))
end
largest(u) = maximum(x -> maximum(abs, x), components(u))

# The root of the residual within a tenth of γ = 1, where it equals r, and the size of the residual there when
# it is a rounding error, or zero. NaN tells that there is no such root. The residual vanishes at γ = 0 as well
# (Ranocha et al. 2020, p. A616). The last value computed is the one at the root.
function chord_root(residual, r::T, tolerance) where {T}
    probe, reach, none = one(T) / 4096, one(T) / 10, (T(NaN), zero(T))
    below, above = residual(1 - probe), residual(1 + probe)
    isfinite(below) && isfinite(above) || return none
    # The method of Newton, then of the secant, nearly always ends here, after one or two values.
    γ, last, slope = one(T), r, (above - below) / 2probe
    while true
        move = -last / slope
        abs(γ + move - 1) <= reach || break         # also when it is undefined
        γ, before, last = γ + move, last, residual(γ + move)
        abs(last) <= tolerance && return γ, zero(T)
        abs(last) < abs(before) / 2 || break
        slope = (last - before) / move
    end
    # Otherwise the search widens from γ = 1 on both sides until the sign changes, and closes on the root.
    lo, hi, f, g, width = 1 - probe, 1 + probe, below, above, probe
    beside(f) = !iszero(f) && signbit(f) == signbit(r)      # the sign has not changed
    while beside(f) && beside(g)
        width < reach || return none
        width = min(2 * width, reach)
        lo, hi = 1 - width, 1 + width
        f, g = residual(lo), residual(hi)
        isfinite(f) && isfinite(g) || return none
    end
    iszero(f) && (residual(lo); return lo, zero(T))
    iszero(g) && (residual(hi); return hi, zero(T))
    beside(f) ? ((lo, f) = (one(T), r)) : ((hi, g) = (one(T), r))
    for n in Iterators.countfrom(1)
        middle = (lo + hi) / 2
        lo < middle < hi || break                   # two neighbouring numbers: what is left is a rounding error
        γ = isodd(n) ? (lo * g - hi * f) / (g - f) : middle    # the chord and the bisection in turn
        lo < γ < hi || (γ = middle)
        last = residual(γ)
        abs(last) <= tolerance && return γ, zero(T)
        isfinite(last) || return none
        signbit(last) == signbit(f) ? ((lo, f) = (γ, last)) : ((hi, g) = (γ, last))
    end
    γ = abs(f) <= abs(g) ? lo : hi
    return γ, abs(residual(γ))
end

# Third differences remove the smooth part of a function and leave its rounding error.
function rounding_noise(f, γ)
    d = sqrt(eps(typeof(γ))) / 2
    a, b, r, c, e = (f(γ + j * d) for j in -2:2)
    return max(abs((a - b) - 2(b - r) + (r - c)), abs((b - r) - 2(r - c) + (c - e))) / 2
end

unsolved_energy(h, t) = "no state near the end of the step h = $h from t = $t has the energy of the start. " *
    "Check that the equation du/dt = L u + N(u, t) conserves the `energy` of the problem. A long step may have to be " *
    "shorter, and over a very short one the energy only changes by its rounding error"
