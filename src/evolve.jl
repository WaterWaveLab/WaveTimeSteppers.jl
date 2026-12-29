# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    EvolutionRestart

A checkpoint with the state and step history needed to resume [`evolve!`](@ref). A run that paused after the
number of steps `stop_after` goes on as if it had never stopped, bit for bit.
The restart is the field `restart` of an [`Evolution`](@ref). It holds a copy of
the state in the field `state`. Save it in a format that preserves its Julia
types, including the random number generator for a noisy run. The function
`observe` and the equation are not kept, except for its `model` if it has one.

# Example

A run that pauses after four steps ends exactly where the unbroken run ends:

```jldoctest
julia> using WaveTimeSteppers

julia> swing!(rate, u, t) = (rate[1] = u[2]; rate[2] = -sin(u[1]));

julia> pendulum = SemilinearProblem(swing!);

julia> u, v = [0.0, 1.0], [0.0, 1.0];

julia> evolve!(u, pendulum, 10.0);

julia> pause = evolve!(v, pendulum, 10.0; stop_after = 4).restart;

julia> evolve!(v, pendulum, pause).time, u == v
(10.0, true)
```
"""
struct EvolutionRestart{T,C,S,M,H,K,G,E}
    state::S
    method::M
    steps::H                               # AdaptiveSteps or EqualSteps
    start::C                               # the clock, as in TimeStepper
    time::Moment{C}
    final::Moment{C}
    last_step::T                           # zero when the past does not belong to the state
    last_error::T
    energy::T
    energy_rounding::T
    memory::K
    rng::G
    saveat::Vector{C}                      # the times of samples still to come
    model::E                               # of the equation, `nothing` when it has none
end

"""
    Evolution

The result of [`evolve!`](@ref), with the time reached, step counts, saved samples and a restart.
Its fields are

- `time`, the time reached;
- `accepted` and `rejected`, the numbers of accepted steps and rejected trials in this call;
- `evaluations`, how often this call evaluated `N`, those for the first trial and for samples inside a step included;
- `smallest` and `largest`, the lengths of the accepted steps;
- `sample_times` and `samples`, the times and states asked for with `saveat`, in the order of the run;
- `stepper`, the [`TimeStepper`](@ref) at the end of the run;
- `restart`, to continue, see [`EvolutionRestart`](@ref).

# Example

```jldoctest
julia> using WaveTimeSteppers

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u .^ 2));

julia> run = evolve!([1.0], decay, 3.0; step = 0.5, saveat = [1.0, 2.0])
Evolution to t = 3.0 with LawsonDP54()
  6 steps of length 0.5, 37 evaluations of N, 2 samples

julia> [round(u[1]; digits = 2) for u in run.samples]    # 1/(1 + t)
2-element Vector{Float64}:
 0.5
 0.33
```
"""
struct Evolution{C,S,K,R}
    time::C
    accepted::Int
    rejected::Int
    evaluations::Int
    smallest::C
    largest::C
    sample_times::Vector{C}
    samples::Vector{S}
    stepper::K
    restart::R
end

"""
    evolve!(u, problem, (t₀, t₁); method = nothing, rtol = 1e-6, atol = nothing,
            first_step = nothing, max_step = nothing, controller = nothing,
            saveat = nothing, observe = nothing, stop_after = nothing,
            max_steps = 10^9, rng = Random.default_rng())
    evolve!(u, problem, (t₀, t₁); step, method = nothing, saveat = nothing,
            observe = nothing, stop_after = nothing, max_steps = 10^9,
            rng = Random.default_rng())
    evolve!(u, problem, duration; start_time = 0, options...)
    evolve!(u, problem, restart; until = restart.final.t, options...)

Return an [`Evolution`](@ref) after advancing the state `u` in place from `t₀` to `t₁`, over a duration, or from a restart.
The first call chooses the steps from a tolerance and the second takes equal steps. The options of
the other two are those of the first two. The library chooses an option left at `nothing`, as the
list below says. A negative duration goes back in time.

The method chooses its steps from its error estimate. With `step = h` it takes
equal steps instead, shortening `h` if needed to fit the duration. A
[`Relaxation`](@ref) adjusts their lengths. A random forcing requires equal
steps forward in time, with `saveat` at step boundaries only.

# Keywords

- `method`, by default [`ETDRK43`](@ref), or [`LawsonDP54`](@ref) for a problem without linear part;
  see [`WaveTimeSteppers`](@ref) for the others. Rates that are all zero still count as a linear part;
- `step`, a positive length for equal steps, instead of the five choices that follow;
- `rtol = 1e-6`, the relative tolerance for each entry in one step;
- `atol`, the absolute tolerance, a number or one number for each field;
  by default one hundredth of `rtol` times the largest modulus in each field at the start.
  For a pair this estimate includes the linear motion due to the other field.
  Give `atol` if the estimate is zero for any field;
- `first_step`, chosen automatically from the equation by default (adapted from [Hairer et al. (1993)](@cite:Hairer1993a), Algorithm (4.14), p. 169), and `max_step`, a bound for the length of a trial;
- `controller`, the law that proposes the next step, by default [`SteadyController`](@ref), which keeps
  the length while it is about right, or [`PIController`](@ref) for a problem without linear part;
- `saveat`, the times, between `t₀` and `t₁` and in any order, at which a copy of the state is kept, one for each time
  given; a time beyond `t₁` by a rounding error only stands for `t₁`;
- `observe`, called as `observe(u, t)` at the start of a new run and after each accepted step, once samples are saved;
- `stop_after`, a number of accepted steps after which the run pauses, to be continued with its `restart`;
- `max_steps = 10^9`, a safeguard: a run that needs more accepted steps in one call stops with an error;
- `rng`, the generator of random numbers of a [`WhiteNoise`](@ref).

# How far to trust a tolerance

In each entry the estimated error of one step must be at most
`atol + rtol max(|old|, |new|)`, before a relaxation ([Hairer et al. (1993)](@cite:Hairer1993a), Eq. (4.10), p. 167). The final error can be much larger (compare [Whalen et al. (2015)](@cite:Whalen2015), p. 590, and [Söderlind and Wang (2006)](@cite:Soderlind2006) on tolerance proportionality).
Repeat an important run with a smaller tolerance and compare. For a weak
wave the absolute tolerance may dominate. Give a smaller `atol` if that
wave matters.

The estimate rests on a few values of `N` in each step. When `N` contains a
forcing that varies quickly, give a `max_step` that follows its oscillations. In
single precision the default tolerance is close to the rounding errors already,
and a smaller one may lose accuracy.

The exponential methods can miss a force that turns rapidly with a wave,
such as a damping of fast waves written in `N`. In a run with a tolerance the pairs
[`ETDRK43`](@ref) and [`Krogstad43`](@ref) look for the trace of such a force on the waves
that turn more than once in a step, whenever the length of the step changes and now and
then between. They warn once if the estimated missed change exceeds twenty tolerances.
Equal steps give no warning. A restart with the same method remembers the warning. This search among five values of `N` is a help and no
proof. It can overlook a force that also turns against the wave, or take such a force for a
damping. Write the damping into the linear part, or choose [`LawsonDP54`](@ref), which
follows the wave.

# To continue a run

Give the state `u` as the first part left it, or a copy of `restart.state`, with
the same `problem` and the `restart`. The run goes on to its former final time, or
to time `until`. It keeps the method, the settings for the steps, the
random number generator for a noisy run and the times of `saveat` still to come.
Give any of these again to replace it. A tolerance after equal steps, or a
`step` after a tolerance, changes the way the steps are chosen. Give `observe`,
`stop_after` and `max_steps` again if needed. The observer is not called a
second time where the run goes on. With an `until` on the other side the run
turns back, and gives up the times of `saveat` that lie behind it.

With unchanged settings and the same final time a run paused with `stop_after`
ends as the unbroken run does, bit for bit. A run
that had reached its final time, and is continued with a later `until`, has ended
one step there, and differs from a run without this stop as two runs with different
steps do.
After a change of the state or of the equation, begin a new run from the time
reached: `evolve!(u, other_problem, (run.time, t₁))`. An equation with a `model`
is recognised, and a restart refuses another one.

# Example

The pendulum `θ″ = −sin θ`, whose energy `θ′²/2 − cos θ` is constant:

```jldoctest
julia> using WaveTimeSteppers

julia> swing!(rate, u, t) = (rate[1] = u[2]; rate[2] = -sin(u[1]));

julia> pendulum = SemilinearProblem(swing!);

julia> u = [0.0, 1.0];

julia> run = evolve!(u, pendulum, 10.0; saveat = [5.0], rtol = 1e-9);

julia> run.time, run.sample_times
(10.0, [5.0])

julia> isapprox(u[2]^2 / 2 - cos(u[1]), -0.5; atol = 1e-8)
true

julia> evolve!(u, pendulum, run.restart; until = 20.0).time
20.0
```
"""
function evolve!(u, p::AbstractTimeProblem, duration::Real; start_time::Real = 0, kwargs...)
    C = clock_type(real_type(u))
    start = C(start_time)
    final = Moment(start) + duration
    if !iszero(duration) && iszero(final - Moment(start))
        throw(ArgumentError(iszero(C(duration)) ? no_length(C, duration) : unseen_step(start, duration)))
    end
    return advance!(u, p, start, final, doubt(duration, C), nothing; given(kwargs)...)
end

function evolve!(u, p::AbstractTimeProblem, times::Tuple{Real,Real}; kwargs...)
    haskey(kwargs, :start_time) && throw(ArgumentError(
        "the pair (t₀, t₁) = $times gives the start already; start_time goes with a duration"))
    C = clock_type(real_type(u))
    start, stop = C(times[1]), C(times[2])
    if times[1] != times[2] && iszero(Moment(stop) - Moment(start))
        throw(ArgumentError(
            "near t = $start the clock cannot separate the endpoints $(times[1]) and $(times[2]), " *
            "since its numbers are $(eps(start)) apart; count the time from a nearer origin"))
    end
    return advance!(u, p, start, Moment(stop), sum(t -> doubt(t, C), times), nothing; given(kwargs)...)
end

function evolve!(u, p::AbstractTimeProblem, r::EvolutionRestart{T}; until::Real = r.final.t, kwargs...) where {T}
    real_type(u) === T || throw(ArgumentError("the restart belongs to a state of $T, and this one holds $(real_type(u))"))
    same_grid(u, r.state) && same_state(u, r.state) || throw(ArgumentError(
        "the state u differs from the one of the restart. Copy the field state of the restart into u to continue, or begin " *
        "a new run from the state that you changed with evolve!(u, problem, (t₀, t₁))"))
    isequal(problem_model(p), r.model) || throw(ArgumentError(
        "the run began with another equation. Its restart remembers values of the former N, so begin a new run " *
        "from the time reached, evolve!(u, problem, ($(r.time.t), t₁))"))
    C, same = typeof(r.start), until == r.final.t
    # Towards another end a new run begins at the time reached.
    start, final = same ? (r.start, r.final) : (r.time.t, Moment(C(until)))
    if !same && until != r.time.t && iszero(final - Moment(start))
        throw(ArgumentError(
            "near t = $start the clock cannot separate the endpoints $(r.time.t) and $until, " *
            "since its numbers are $(eps(start)) apart; count the time from a nearer origin"))
    end
    unsure = same ? doubt(final - Moment(start), C) : doubt(start, C) + doubt(until, C)
    # A choice of the other kind given now, a step or a tolerance, replaces the former way of choosing the steps.
    now = given(kwargs)
    replaced = r.steps isa EqualSteps ? any(in(ADAPTIVE), keys(now)) : haskey(now, :step)
    former = replaced ? (;) : settings(r.steps)
    generator = r.rng === nothing ? (;) : (; rng = copy(r.rng))
    return advance!(u, p, start, final, unsure, r; method = r.method, former..., generator..., now...)
end

const ADAPTIVE = (:rtol, :atol, :first_step, :max_step, :controller)
const KEYWORDS = (:method, :step, ADAPTIVE..., :saveat, :observe, :stop_after, :max_steps, :rng)
# The options that were given. The library, or the run that goes on, chooses one that is nothing.
function given(kwargs)
    k = findfirst(!in(KEYWORDS), keys(kwargs))
    k === nothing || throw(ArgumentError("evolve! has no keyword $(keys(kwargs)[k]); it takes $(join(KEYWORDS, ", ", " and "))"))
    return NamedTuple(k => v for (k, v) in pairs(kwargs) if v !== nothing)
end

function advance!(u, p, start::C, final::Moment{C}, unsure, restart; method = default_method(p), step = nothing,
                  rtol = nothing, atol = nothing, first_step = nothing, max_step = nothing, controller = nothing, saveat = nothing,
                  observe = nothing, stop_after::Union{Nothing,Integer} = nothing, max_steps::Integer = 10^9,
                  rng::AbstractRNG = default_rng()) where {C}
    T, span = real_type(u), final - Moment(start)
    isfinite(span) || throw(ArgumentError("both ends of the run must be finite times (got the start $start and the end $(final.t))"))
    iszero(span) || abs(span) >= 100 * eps(start) || throw(ArgumentError(
        "near t = $start the clock cannot follow a run of the length $span, since its numbers are $(eps(start)) apart; " *
        "count the time from a nearer origin"))
    vanishes(T, span) && throw(ArgumentError(no_length(T, span)))
    unused = step === nothing ? () : findall(!isnothing, (; rtol, atol, first_step, max_step, controller))
    isempty(unused) || throw(ArgumentError("equal steps, step = $step, do not use $(join(unused, ", ", " and ")); give one or the other"))
    stop_after === nothing || stop_after > 0 || throw(ArgumentError("stop_after is a positive number of steps (got $stop_after)"))
    controller isa Union{Nothing,StepController} || throw(ArgumentError("controller must be a law such as PIController() (got $(repr(controller)))"))
    s = TimeStepper(p, u; method, start_time = start, rng)
    former = restart === nothing ? nothing : restart.steps
    restart === nothing || restore!(s, u, restart)
    begin_step!(u, s, zero(T))
    arrive!(s, final)
    run = Progress(s, final, saveat, restart)
    steps = if step === nothing
        AdaptiveSteps(u, s, final, T(something(rtol, T(1) / 10^6)), deepcopy(atol), first_step, T(something(max_step, Inf)),
                      something(controller, default_controller(problem_linear(s.problem))), former)
    else
        equal_steps(s, final, C(step), unsure, doubt(step, C), restart === nothing || restart.method != method ? nothing : former)
    end
    s.kick === nothing || all(m -> on_grid(steps, s, m), run.moments) || throw(ArgumentError(
        "with a random forcing the state is known at the ends of the steps only; choose step so that every time of saveat is one of them"))
    record!(run, s, u, false)
    observe === nothing || restart !== nothing || observe(u, current_time(s))
    limit = min(max_steps, something(stop_after, max_steps))
    while s.time != final && run.accepted < limit
        count!(run, s, advance_once!(steps, u, s, final))
        arrive!(s, final)
        record!(run, s, u)
        observe === nothing || observe(u, current_time(s))
    end
    s.time == final || run.accepted < max_steps || throw(ErrorException(
        "evolve! took max_steps = $max_steps steps and reached t = $(current_time(s)) only, on the way to $(final.t); " *
        "raise max_steps, loosen the tolerance, or look whether the solution becomes singular"))
    continues = same_state(u, s.right)     # the observer may have changed the state
    checkpoint = EvolutionRestart(duplicate(u), method, steps, start, s.time, final,
                                  continues ? s.last_step : zero(T), s.last_error, s.energy, s.energy_rounding, memory(s.kernel),
                                  s.kick === nothing ? nothing : copy(s.rng), run.times[length(run.samples)+1:end], problem_model(p))
    return Evolution(current_time(s), run.accepted, run.rejected, problem_evaluations(s.problem),
                     run.accepted == 0 ? zero(C) : run.smallest, run.largest,
                     run.times[1:length(run.samples)], run.samples, s, checkpoint)
end

# End the run when what is left is too short for the clock, or for the numbers of the state.
function arrive!(s::TimeStepper{T}, final) where {T}
    (final.t == s.time.t || iszero(T(final - s.time))) && (s.time = final)
    return nothing
end

# The choice of the steps ---------------------------------------------------------------------------------

# Steps chosen from the error estimate. The next trial is zero when no step was needed yet.
mutable struct AdaptiveSteps{T,A,B,L}
    const rtol::T
    const atol::A                          # as it was given, `nothing` for the default
    const floors::B                        # the absolute tolerance of each field, `nothing` when no step was needed yet
    const max_step::T
    const controller::L
    next::T
end
settings(a::AdaptiveSteps) = (; a.rtol, a.atol, a.max_step, a.controller, first_step = iszero(a.next) ? nothing : a.next)

function AdaptiveSteps(u, s::TimeStepper{T}, final, rtol, atol, first_step, max_step, controller, former) where {T}
    error_order(s.kernel) > 0 || throw(ArgumentError(no_error_estimate(s.method)))
    s.kick === nothing || throw(ArgumentError(RANDOM_NEEDS_EQUAL_STEPS))
    max_step > 0 || throw(ArgumentError("max_step must be positive (got $max_step)"))
    first_step === nothing || first_step > 0 || throw(ArgumentError("first_step must be positive (got $first_step)"))
    first_step === nothing || !vanishes(T, first_step) || throw(ArgumentError(no_length(T, first_step)))
    h = first_step === nothing ? zero(T) : T(first_step)
    # The default absolute tolerance follows the size of the fields at the start of the run, not at a pause.
    kept = former isa AdaptiveSteps && (former.atol, former.rtol) == (atol, rtol) ? former.floors : nothing
    s.time == final && return AdaptiveSteps(rtol, atol, kept, max_step, controller, h)
    floors = kept === nothing ? tolerances(atol, problem_linear(s.problem), u, rtol, final - s.time) : kept
    iszero(h) && (h = first_trial(u, s, T(final - s.time), max_step, rtol, floors))
    return AdaptiveSteps(rtol, atol, floors, max_step, controller, h)
end

function advance_once!(steps::AdaptiveSteps, u, s::TimeStepper{T}, final) where {T}
    h, remaining = min(steps.next, steps.max_step), T(final - s.time)
    last = h >= abs(remaining) * (1 - 4 * eps(T)) - 4 * eps(final - Moment(s.start))
    trial = last ? remaining : before_end(s.method, copysign(h, remaining), remaining)
    result = controlled_step!(u, s, trial, steps.rtol, steps.floors, steps.controller, 20, last ? final : nothing)
    steps.next = abs(result.next)
    # A step cut short to meet the end says little about the next one, when the run is continued. The length
    # planned before it stays, and the law forgets its small error.
    if abs(trial) < h && result.rejected == 0
        steps.next, s.last_error = h, T(NaN)
    end
    return result.rejected
end
# A relaxed step lasts up to a tenth longer than its trial `h`, and must not pass the end of the run.
before_end(method, h, remaining) = h
before_end(::Relaxation, h, remaining) = abs(h) > oftype(remaining, 0.9) * abs(remaining) ? oftype(h, remaining / 2) : h

# Equal steps from `origin` to `final`, `index` of `count` taken, for a step asked as `h`.
mutable struct EqualSteps{C}
    const h::C
    const origin::Moment{C}
    const final::Moment{C}
    const count::Int
    index::Int
end
settings(e::EqualSteps) = (; step = e.h)
step_length(e::EqualSteps) = (e.final - e.origin) / e.count
function time_at(e::EqualSteps, n)
    n == e.count && return e.final
    part(x) = abs(x) < floatmax(x) / e.count ? x * n / e.count : x / e.count * n
    length = span(e.final, e.origin)
    return e.origin + part(length.t) + part(length.rest)
end

# The numbers given are known to within `unsure`, for the duration, and `step_unsure`, for the step h.
function equal_steps(s::TimeStepper, final, h, unsure, step_unsure, former)
    h > 0 && isfinite(h) || throw(ArgumentError("step must be positive (got $h)"))
    # The remaining steps of a run that was paused are those that it would have taken.
    former isa EqualSteps && former.h == h && former.final == final && return EqualSteps(h, former.origin, final, former.count, former.index)
    # The rounding errors of the numbers given must not add a step, nor make one longer than h by more than a thousandth.
    remaining = abs(final - s.time)
    count = remaining / h
    whole = round(count)
    count <= whole || (count - whole) * h <= min(2 * (unsure + count * step_unsure), whole * h / 1000) || (whole = ceil(count))
    whole < maxintfloat(Float64) || throw(ArgumentError("a run of the length $remaining in steps of $h would never end"))
    steps = EqualSteps(h, s.time, final, max(1, Int(whole)), 0)
    far = max(abs(current_time(s)), abs(final.t))
    iszero(count) || abs(step_length(steps)) >= eps(far) || throw(ArgumentError(unseen_step(far, h)))
    return steps
end

function advance_once!(steps::EqualSteps, u, s::TimeStepper, final)
    h = step_length(steps)
    if s.method isa Relaxation             # the length of each step is γh: the last one ends at the final time
        remaining = final - s.time
        last = abs(remaining) <= abs(h) + 4 * eps(final - steps.origin)
        single_step!(u, s, last ? remaining : before_end(s.method, h, remaining), last ? final : nothing)
    else
        steps.index += 1
        single_step!(u, s, h, time_at(steps, steps.index))
    end
    return 0
end

function on_grid(steps::EqualSteps, s, m)
    h = step_length(steps)
    iszero(h) && return true
    n = (m - steps.origin) / h
    return n > steps.count || same_time(s, m, time_at(steps, round(Int, n)), h)      # or it comes after this run
end

# The length of the first trial, adapted from Hairer, Nørsett and Wanner (1993), Sect. II.4, p. 169,
# algorithm (4.14). It uses the nonlinear term alone when linear motion is integrated exactly.
function first_trial(u, s::TimeStepper{T}, remaining, max_step, rtol, atol) where {T}
    s.rotation === nothing && return first_trial_generic(u, s, s.kernel, remaining, max_step, rtol, atol)
    longest, direction = min(abs(remaining), max_step), sign(remaining)
    k, L, t = rate_holder(s.kernel), problem_linear(s.problem), current_time(s)
    start_rate!(k, s.problem, u, t, true)
    zero_state!(s.scratch)
    d₀, d₁ = scaled_error(u, u, s.scratch, atol, rtol), scaled_error(k.first, u, s.scratch, atol, rtol)
    h₀ = iszero(d₁) ? longest / 100 : min(d₀ / d₁ / 100, longest)
    iszero(h₀) && (h₀ = longest / 10^6)
    copy_state!(s.trial, u)
    add_state!(s.trial, direction * h₀, k.first)
    rotate!(s.trial, s.rotation, L, direction * h₀)
    s.problem.nonlinear!(s.estimate, s.trial, t + direction * h₀)
    copy_state!(s.trial, k.first)
    rotate!(s.trial, s.rotation, L, direction * h₀)
    add_state!(s.estimate, -one(T), s.trial)
    d₂ = scaled_error(s.estimate, u, s.scratch, atol, rtol) / h₀
    isfinite(d₂) || return h₀ / 100
    d = max(d₁, d₂)
    h₁ = iszero(d) ? longest : (1 / (100 * d))^(1 / T(error_order(s.kernel)))
    return min(100h₀, h₁, longest)
end

function first_trial_generic(u, s::TimeStepper{T}, kernel, remaining, max_step, rtol, atol) where {T}
    longest = min(abs(remaining), max_step)
    if s.problem isa SemilinearProblem
        t = current_time(s)
        s.problem.nonlinear!(s.trial, u, t)
        add_linear!(s.trial, one(T), s.problem.linear, u)
        zero_state!(s.scratch)
        d₀ = scaled_error(u, u, s.scratch, atol, rtol)
        d₁ = scaled_error(s.trial, u, s.scratch, atol, rtol)
        h₀ = iszero(d₁) ? longest / 100 : min(d₀ / d₁ / 100, longest)
        return max(iszero(h₀) ? longest / 10^6 : h₀, eps(T) * max(one(T), abs(T(t))))
    end
    return min(longest, max(longest / 100, rtol^(one(T) / T(max(1, error_order(kernel))))))
end

# What a run counts and keeps ------------------------------------------------------------------------------

mutable struct Progress{C,S}
    accepted::Int
    rejected::Int
    smallest::C
    largest::C
    const times::Vector{C}                 # the times of saveat, in the order of the run
    const moments::Vector{Moment{C}}       # the same, but the end of the run for one that misses it by a rounding error
    const samples::Vector{S}
end

# The times `saveat` given now, or else those left by the run that is continued, which may lie beyond its new end.
function Progress(s::TimeStepper, final::Moment{C}, saveat, restart) where {C}
    times = vec(C[t for t in (saveat !== nothing ? saveat : restart !== nothing ? restart.saveat : ())])
    # A run without duration keeps the samples that are left, on whichever side they lie.
    way = final != s.time || isempty(times) ? final - s.time : Moment(times[1]) - s.time
    ahead(m) = way < 0 ? s.time - m : m - s.time
    moments = map(times) do t
        m = Moment(t)
        nearest = ahead(m) < 0 ? s.time : ahead(m) > ahead(final) ? final : m
        same_time(s, m, nearest, C(Inf)) && return nearest
        saveat === nothing || throw(ArgumentError(
            "the times of saveat must lie between $(current_time(s)) and $(final.t) (got $t)" *
            (restart === nothing ? "" : "; a restart keeps those still to come, which need not be given again")))
        return m
    end
    order = filter(i -> ahead(moments[i]) >= 0, sortperm(moments; by = ahead))
    return Progress{C,typeof(s.trial)}(0, 0, C(Inf), zero(C), times[order], moments[order], typeof(s.trial)[])
end

function count!(run::Progress, s, rejected)
    run.accepted += 1
    run.rejected += rejected
    run.smallest = min(run.smallest, abs(s.last_step))
    run.largest = max(run.largest, abs(s.last_step))
    return nothing
end

# Keep the samples whose time has been reached. A run that begins has no step yet to look into.
function record!(run::Progress, s, u, inside = true)
    while length(run.samples) < length(run.moments)
        m = run.moments[length(run.samples)+1]
        if same_time(s, m, s.time)
            push!(run.samples, duplicate(u))
        elseif inside && signbit(m - s.time) != signbit(s.last_step)
            push!(run.samples, step_inside!(new_state(u), s, m))
        else
            break
        end
    end
    return nothing
end

duplicate(u) = copy_state!(new_state(u), u)

# What each method keeps of the past -----------------------------------------------------------------------

memory(k) = nothing
memory(k::LawsonStages) = (first = k.known ? duplicate(k.first) : nothing, polynomial = memory(k.polynomial))
memory(::Nothing) = nothing
memory(k::ExponentialStages) = (; k.warned, k.alike, k.counted_h, k.checked,
                                  first = k.endpoint && k.known ? duplicate(k.first) : nothing)
memory(p::ForcePolynomial) = iszero(p.step) ? nothing :
    (previous = duplicate(p.previous), older = p.degree > 0 && p.hermite || !iszero(p.older_step) ? duplicate(p.older) : nothing,
     step = p.step, older_step = p.older_step)
memory(k::AdamsStages) = (past = [duplicate(k.past[j]) for j in 1:k.count], h = k.h)

remember!(k, ::Nothing) = nothing
function remember!(k::LawsonStages, m::NamedTuple)
    k.known = m.first !== nothing
    k.known && copy_state!(k.first, m.first)
    return remember!(k.polynomial, m.polynomial)
end
function remember!(k::ExponentialStages, m::NamedTuple)
    k.warned, k.alike, k.counted_h, k.checked = m.warned, m.alike, m.counted_h, m.checked
    k.known = m.first !== nothing
    k.known && copy_state!(k.first, m.first)
    return nothing
end
function remember!(p::ForcePolynomial, m::NamedTuple)
    copy_state!(p.previous, m.previous)
    m.older === nothing || copy_state!(p.older, m.older)
    p.step, p.older_step = m.step, m.older_step
    return nothing
end
function remember!(k::AdamsStages, m::NamedTuple)
    k.count, k.h = length(m.past), m.h
    foreach(copy_state!, k.past, m.past)
    return nothing
end

function restore!(s::TimeStepper, u, r::EvolutionRestart)
    s.time = s.previous = r.time
    r.method == s.method || return s
    continues = !iszero(r.last_step)
    # Keep the checks across a pause, but discard the force if the observer changed the state.
    (continues || s.kernel isa ExponentialStages) && remember!(s.kernel, r.memory)
    continues || forget!(s.kernel)
    if continues
        copy_state!(s.right, u)
        s.last_step, s.last_error, s.energy, s.energy_rounding, s.started = r.last_step, r.last_error, r.energy, r.energy_rounding, true
    end
    return s
end
