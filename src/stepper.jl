# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    TimeStepper(problem, u; method = nothing, start_time = 0, rng = Random.default_rng())

Prepare the storage that advances states of the form of `u`, for a loop of your
own with [`step!`](@ref) or [`adaptive_step!`](@ref). The `method` is by default
that of [`evolve!`](@ref). The stepper holds the time,
see [`current_time`](@ref), and copies of the state at both ends of the
last step. When you change `u` between steps, the stepper
notices it and starts its past afresh. One stepper serves one trajectory.

The time is counted in double precision, or in that of the state when it is higher.

# Example

The linear oscillation `u′ = −iu` is exact for every step:

```jldoctest
julia> using WaveTimeSteppers

julia> zero!(rate, u, t) = fill!(rate, 0);

julia> problem = SemilinearProblem(zero!, DiagonalLinear([-im]));

julia> u = [1.0 + 0.0im];

julia> stepper = TimeStepper(problem, u);

julia> for n in 1:4
           step!(u, stepper, π / 2)
       end

julia> u ≈ [1], current_time(stepper) ≈ 2π
(true, true)
```
"""
mutable struct TimeStepper{T,C,S,M,P,K,R,W,G}
    const method::M
    const problem::P
    const kernel::K
    const rotation::R
    const kick::W
    const rng::G
    const trial::S
    const estimate::S                      # the error estimate of the last trial
    const scratch::S
    const left::S                          # the state at the start of the last accepted step
    const right::S                         # the state to which the past belongs, once `started`
    const start::C                         # where the trajectory begins: its size tells the rounding of the times given
    time::Moment{C}
    previous::Moment{C}                    # the time at the start of the last accepted step
    last_step::T                           # zero before the first step, and once a change of the state was noticed
    last_error::T
    energy::T                              # the energy that a Relaxation keeps, and its measured rounding error
    energy_rounding::T
    started::Bool
end

needs_rotation(::TimeMethod) = true
allows_relaxation(::TimeMethod) = true
allows_relaxation(::LawsonAdamsBashforth) = false
allows_noise(::TimeMethod) = true
allows_noise(::LawsonAdamsBashforth) = false
is_time_symmetric(::TimeMethod) = false

function make_kernel(base::TimeMethod, problem::AbstractTimeProblem, u)
    problem isa SemilinearProblem || throw(ArgumentError(
        "$(nameof(typeof(base))) requires a SemilinearProblem (got $(nameof(typeof(problem))))"))
    return make_kernel(base, problem_linear(problem), u)
end
default_method(p::AbstractTimeProblem) = default_method(problem_linear(p))

function TimeStepper(problem::AbstractTimeProblem, u; method = nothing, start_time::Real = 0,
                     rng::AbstractRNG = default_rng())
    method = something(method, default_method(problem))
    T = real_type(u)
    C = clock_type(T)
    isfinite(C(start_time)) || throw(ArgumentError("start_time must be finite (got $start_time)"))
    relaxed = method isa Relaxation
    base = relaxed ? method.method : method
    base isa TimeMethod || throw(ArgumentError(
        "method must be a time-stepping method with its parentheses, such as ETDRK43() (got $method)"))
    any(isempty, components(u)) && throw(ArgumentError("a field of the state is empty"))
    p = adapt_problem(problem, u)
    L = problem_linear(p)
    wn = problem_noise(p)
    if relaxed
        problem_energy(p) === nothing && throw(ArgumentError(
            "Relaxation needs the conserved energy: SemilinearProblem(nonlinear!, linear; energy = u -> ...)"))
        wn === nothing && growth_bounds(L, T) == (0, 0) || throw(ArgumentError(
            "Relaxation preserves an energy, and so needs a problem without damping and noise"))
    end
    if wn !== nothing && !allows_noise(base)
        base isa LawsonAdamsBashforth && throw(ArgumentError(
            "LawsonAdamsBashforth relies on a smooth past, which a random forcing does not give; choose a one-step method"))
        throw(ArgumentError("$(nameof(typeof(base))) does not support WhiteNoise random forcing; choose a one-step Lawson or ETD method"))
    end
    if wn !== nothing && !(L isa Union{NoLinear,DiagonalLinear,PairLinear})
        throw(ArgumentError(
            "WhiteNoise random forcing supports NoLinear, DiagonalLinear and PairLinear (got $(nameof(typeof(L))))"))
    end
    rot = needs_rotation(base) ? Rotation(L, u) : nothing
    return TimeStepper(method, p, make_kernel(base, p, u), rot, make_kick(wn, L, u), rng,
                       new_state(u), new_state(u), new_state(u), new_state(u), new_state(u),
                       C(start_time), Moment(C(start_time)), Moment(C(start_time)), zero(T), T(NaN), T(NaN), zero(T), false)
end

# The long train breaks the tie in worst cost between the exponential pairs.
# Without a linear part the default is the fifth-order Lawson pair.
default_method(::LinearPart) = ETDRK43()
default_method(::Union{NoLinear,DiagonalLinear{<:Tuple{Vararg{Nothing}}}}) = LawsonDP54()

"""
    current_time(stepper)

Return the time reached by a [`TimeStepper`](@ref), the `t` of `N(u, t)`. The
clock keeps twice the digits that it shows, so that the rounding errors of many
steps do not add up.

# Example

Ten steps of 0.1 end at one, which a plain sum misses:

```jldoctest
julia> using WaveTimeSteppers

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u));

julia> u = [1.0];

julia> stepper = TimeStepper(decay, u);

julia> foreach(_ -> step!(u, stepper, 0.1), 1:10)

julia> current_time(stepper), foldl(+, fill(0.1, 10))
(1.0, 0.9999999999999999)
```
"""
current_time(s::TimeStepper) = s.time.t

"""
    method_order(method)

Return the order of accuracy of a method. For a smooth deterministic problem
with fixed `L`, the error at a fixed time falls like `h^order` for small steps.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(LawsonDP54()), method_order(LawsonVerner(8))
(5, 8)
```
"""
method_order(m::LawsonMethod) = table(Float64, base_method(m)).order
method_order(m::ExponentialMethod) = table(m).order
method_order(m::LawsonAdamsBashforth) = m.order

"""
    has_error_estimate(method)

Tell whether the time method estimates the error of each step, so that it can
choose its steps from a tolerance. For the others give `step = h` to [`evolve!`](@ref).

```jldoctest
julia> using WaveTimeSteppers

julia> has_error_estimate(LawsonDP54()), has_error_estimate(LawsonRK4())
(true, false)
```
"""
has_error_estimate(m::LawsonMethod) = !isempty(table(Float64, base_method(m)).defect)
has_error_estimate(m::ExponentialMethod) = !isempty(defect(table(m)))
has_error_estimate(::LawsonAdamsBashforth) = false

# The time after a step of length h, which is `to` when the step was chosen to end there.
time_after(s, h, ::Nothing) = s.time + h
time_after(s, h, to::Moment) = to
step_times(s, h, to) = StepTimes(current_time(s), time_after(s, h, to).t)

# Whether the time moves by a step h, and what to say when it does not.
sees(s, h, to = nothing) = time_after(s, h, to).t != current_time(s)
unseen_step(t, h) = "near t = $t the clock does not see a step as short as $h; count the time from a nearer origin"
vanishes(::Type{T}, h) where {T} = iszero(T(h)) && !iszero(h)
no_length(::Type{T}, h) where {T} = "the time $h is too short for the numbers of the state, of the type $T; choose another unit of time"

function begin_step!(u, s::TimeStepper{T}, h) where {T}
    separate(u)
    same_grid(u, s.trial) && all(map((x, y) -> eltype(x) == eltype(y), components(u), components(s.trial))) ||
        throw(DimensionMismatch("the state does not have the form of the one given to TimeStepper"))
    vanishes(T, h) && throw(ArgumentError(no_length(T, h)))
    h = T(h)
    isfinite(h) || throw(ArgumentError("the step must be finite (got $h)"))
    isfinite((s.time + h).t) || throw(ArgumentError("the step $h from t = $(current_time(s)) leaves the range of the clock"))
    s.kick === nothing || h >= 0 || throw(ArgumentError("a random forcing acts forward in time only (got the step $h)"))
    iszero(h) || !iszero(s.last_step) || sees(s, h) || throw(ArgumentError(unseen_step(current_time(s), h)))
    if !s.started
        probe_problem!(u, s, s.kernel)
        s.started = true
    elseif !same_state(u, s.right)
        finite_state(u) || throw(DomainError(h, "the state holds infinite or undefined values at t = $(current_time(s))"))
        forget!(s.kernel)
        s.last_step, s.last_error, s.energy, s.energy_rounding = zero(T), T(NaN), T(NaN), zero(T)
    else
        return h
    end
    copy_state!(s.right, u)
    return h
end

# The first evaluation of N also finds the two usual mistakes in writing it.
probe_problem!(u, s::TimeStepper, ::Union{LawsonStages,ExponentialStages,AdamsStages}) = check_problem!(u, s)
function probe_problem!(u, s::TimeStepper, kernel)
    finite_state(u) || throw(ArgumentError(
        "the initial state, at t = $(current_time(s)), holds infinite or undefined values; look for them with all(isfinite, x) in each field x"))
    return nothing
end

function check_problem!(u, s::TimeStepper{T}) where {T}
    finite_state(u) || throw(ArgumentError(
        "the initial state, at t = $(current_time(s)), holds infinite or undefined values; look for them with all(isfinite, x) in each field x"))
    k = rate_holder(s.kernel)
    each_field(x -> fill!(x, eltype(x)(T(NaN))), k.rates[1])
    copy_state!(s.scratch, u)
    start_rate!(k, s.problem, u, current_time(s), true)
    same_state(u, s.scratch) || throw(ArgumentError(
        "nonlinear!(rate, u, t) changed the state u; it may only write into rate. Give u its values again before a new run"))
    finite_state(k.rates[1]) || throw(ArgumentError(
        "nonlinear!(rate, u, t) left some entries of rate unwritten, infinite or undefined; " *
        "fill the whole array in place, for example with rate .= ..."))
    return nothing
end
rate_holder(k) = k
rate_holder(k::AdamsStages) = k.starter

# Accept the trial as the state after a step of length H, which ends at the time `to` if one was given. `unchanged` tells
# that it is the result of the method itself, so that the last evaluation of N belongs to it.
function finish_step!(u, s::TimeStepper, H, unchanged, to)
    s.kick === nothing ? accept!(s.kernel, problem_linear(s.problem), u, s.trial, H, unchanged) : forget!(s.kernel)
    copy_state!(s.left, u)
    copy_state!(u, s.trial)
    copy_state!(s.right, u)
    s.previous, s.time = s.time, time_after(s, H, to)
    s.last_step = H
    return u
end

"""
    step!(u, stepper, h)

Advance the state `u` in place by one step of length `h`, negative to go back
in time, and return it. A random forcing requires a positive step. No error is estimated; see [`adaptive_step!`](@ref).
With a [`Relaxation`](@ref) the step has the length `γh`, with `γ` close to
one, and [`current_time`](@ref) tells the time reached.

# Example

One second of free fall from a height of 10 m:

```jldoctest
julia> using WaveTimeSteppers

julia> fall!(rate, u, t) = (rate[1] = u[2]; rate[2] = -9.81);

julia> fall = SemilinearProblem(fall!);

julia> u = [10.0, 0.0];                    # the height and the velocity

julia> step!(u, TimeStepper(fall, u), 1.0) ≈ [10 - 9.81 / 2, -9.81]
true
```
"""
step!(u, s::TimeStepper, h::Real) = single_step!(u, s, h, nothing)

# The state from which the motion starts: u itself, or a copy with the first random increment.
first_kick!(u, s, ::Nothing, h) = u
function first_kick!(u, s, k::Kick, h)
    h == k.h || prepare_kick!(k, s.problem.noise, s.problem.linear, h)
    forget!(s.kernel)                              # the force known at u is not that of the new start
    return add_noise!(copy_state!(s.scratch, u), k.before, k, s.rng)
end

# With a time `to`, a step of length h that ends there: a relaxed one then lasts h itself.
function single_step!(u, s::TimeStepper, h, to)
    h = begin_step!(u, s, h)
    iszero(h) && return u
    sees(s, h, to) || throw(ArgumentError(unseen_step(current_time(s), h)))
    t = step_times(s, h, to)
    trial!(s.trial, nothing, s.kernel, s.problem, first_kick!(u, s, s.kick, h), t, h, true)
    s.kick === nothing || add_noise!(s.trial, s.kick.after, s.kick, s.rng)
    finite_state(s.trial) || throw(DomainError(h,
        "the step h = $h from t = $(t.first) gave infinite or undefined values; choose a shorter step, " *
        "and look whether the shortest waves of the state grow"))
    H, unchanged = settle!(s, s.method, u, t, h; land = to !== nothing)
    isfinite(H) || throw(DomainError(h, unsolved_energy(h, t.first)))
    finish_step!(u, s, H, unchanged, to)
    s.last_error = oftype(h, NaN)
    return u
end

"""
    adaptive_step!(u, stepper, h; rtol = 1e-6, atol = nothing,
                   controller = nothing, max_retries = 20)

Advance the state `u` in place by one accepted step of a method with an error
estimate. Try `h` first and shorten it if the estimate exceeds the tolerance.
Return `(taken, next, error, rejected)` giving the signed length of the step,
the signed length proposed for the next one, the estimated error relative to the
tolerance, and the number of rejected trials.

The reported error is the largest over all entries of `|estimate|/(atol + rtol max(|old|, |new|))`.
Give `atol` as a number or one number for each field. The default is computed
as in [`evolve!`](@ref), here from the current state and the trial length on
each call. The next length follows the [`SteadyController`](@ref) with a linear part
and the [`PIController`](@ref) without one, unless you name another law. A [`Relaxation`](@ref)
multiplies the length by a number `γ` close to one, which may exceed one.
The error is estimated before this correction.

# Example

The logistic growth `u′ = u(1 − u)`, up to time 2 exactly:

```jldoctest
julia> using WaveTimeSteppers

julia> growth = SemilinearProblem((rate, u, t) -> (rate .= u .* (1 .- u)));

julia> u = [0.5];

julia> stepper = TimeStepper(growth, u);

julia> let h = 0.1
           while current_time(stepper) < 2
               left = 2 - current_time(stepper)
               h = adaptive_step!(u, stepper, min(h, left); rtol = 1e-9).next
           end
       end

julia> isapprox(u[1], 1 / (1 + exp(-2)); rtol = 1e-8)
true
```
"""
function adaptive_step!(u, s::TimeStepper{T}, h::Real; rtol::Real = T(1) / 10^6, atol = nothing,
                        controller::Union{Nothing,StepController} = nothing, max_retries::Integer = 20) where {T}
    error_order(s.kernel) > 0 || throw(ArgumentError(no_error_estimate(s.method)))
    s.kick === nothing || throw(ArgumentError(RANDOM_NEEDS_EQUAL_STEPS))
    isfinite(h) && !iszero(h) || throw(ArgumentError("an adaptive step starts from a trial of finite length other than zero (got $h)"))
    max_retries >= 0 || throw(ArgumentError("max_retries must not be negative (got $max_retries)"))
    floors = tolerances(atol, problem_linear(s.problem), u, T(rtol), h)
    law = something(controller, default_controller(problem_linear(s.problem)))
    return controlled_step!(u, s, h, T(rtol), floors, law, max_retries, nothing)
end

# With a time `to`, a step of this length that is accepted at once ends there, and a relaxed one lasts exactly as long.
function controlled_step!(u, s::TimeStepper{T}, length, rtol, atol, controller, max_retries, to) where {T}
    h, k = begin_step!(u, s, length), error_order(s.kernel)
    previous, safety = signbit(h) == signbit(s.last_step) ? s.last_error : T(NaN), T(9) / 10
    unsolved = 0                                    # trials that met the tolerance without the energy of the start
    tried = zero(T)
    for rejected in 0:max_retries
        rejected == 0 || (to = nothing)
        sees(s, h, to) || break                     # the time would stand still
        tried = h
        t = step_times(s, h, to)
        trial!(s.trial, s.estimate, s.kernel, s.problem, u, t, h, true)
        e = scaled_error(s.estimate, u, s.trial, atol, rtol)
        met = e <= 1 && finite_state(s.trial)
        seen = met ? look(s.kernel, s, u, h, atol, rtol) : nothing     # before a relaxation repeats some of the stages
        H, unchanged = met ? settle!(s, s.method, u, t, h; land = to !== nothing, short = unsolved > 2) : (T(NaN), false)
        if isfinite(H)
            measured = max(e, eps(T))
            factor = safety * step_factor(controller, measured, previous, abs(H / s.last_step), k)
            finish_step!(u, s, H, unchanged, to)
            heed!(s.kernel, s.method, seen, t.first, h)
            s.last_error = measured
            next = holds(controller, factor) ? h : H * clamp(factor, T(1) / 5, rejected > 0 ? one(T) : T(5))
            return (taken = H, next = next, error = e, rejected = rejected)
        end
        # The search for the energy succeeds in short steps. After five failures the energy is not a constant.
        met && (unsolved += 1) == 5 && break
        rejected == max_retries && break
        shrink = 1 < e < Inf ? safety * step_factor(ElementaryController(), e, previous, one(T), k) : T(1) / 5
        h *= clamp(shrink, T(1) / 5, safety)
    end
    unsolved > 0 && throw(DomainError(length, unsolved_energy(tried, current_time(s))))
    throw(DomainError(length, "no step from t = $(current_time(s)) met the tolerance" * (iszero(tried) ? "" : ", down to the length $(abs(tried))") *
                              (sees(s, h) ? "" : ", and the clock does not see one as short as $(abs(h))") *
                              "; the solution may be singular there, or the shortest waves of the state grow"))
end

# What a wave can hide depends on the length of the step. A look costs up to a third of a small step, and much less than
# the functions of a new length. Of the accepted steps of one length that follow each other the numbers 1, 2, 4, 8, ... are
# looked at, and about one in sixteen besides, spaced by the golden ratio, so that a force that returns periodically cannot
# always fall between two looks. A look gives the number of the step and the change missed. It is heeded once the step is
# accepted, and one warning is enough for a run.
look(k, s, u, h, atol, rtol) = nothing
function look(k::ExponentialStages, s, u, h, atol, rtol)
    (k.warned || !turns_fast(k, h)) && return nothing
    n = h == k.counted_h ? k.alike + 1 : 1
    due = ispow2(n) || mod(n * Base.MathConstants.golden, 1) < 1 / 16
    return n, due ? missed_change(k, s.problem.linear, u, s.trial, h, atol, rtol) : zero(rtol)
end
heed!(k, method, ::Nothing, t, h) = nothing
function heed!(k::ExponentialStages, method, (n, missed)::Tuple, t, h)
    k.alike, k.counted_h = n, h
    missed > 20 || return nothing
    k.warned = true
    times = missed < 1e6 ? round(Int, round(missed; sigdigits = 2)) : round(missed; sigdigits = 2)
    @warn "$method may miss a part of N that turns with a wave faster than the steps, such as a damping. It averages this " *
          "part out, and its error estimate hardly sees it. In the step of length $(round(Float64(h); sigdigits = 3)) from " *
          "t = $t the change missed may reach $times times the tolerance. Move the part of N proportional to the wave into " *
          "the linear part, or compare with LawsonDP54(), which follows the wave."
    return nothing
end

const RANDOM_NEEDS_EQUAL_STEPS = "a random forcing needs equal steps: use step!, or evolve! with step = ... instead of the tolerances"
no_error_estimate(method) = "$method gives no error estimate, so that the step cannot be chosen from a tolerance; " *
    "give equal steps with step = ..., or choose a pair such as ETDRK43() or LawsonDP54()"

"""
    interpolate!(out, stepper, t)

Write into `out` the state at time `t` inside the last accepted step, and
return it. With a random forcing only the two ends are available. An interior
value costs a shorter step from the start, without a new error estimate. For this
[`LawsonAdamsBashforth`](@ref) uses [`LawsonRK4`](@ref), and [`Relaxation`](@ref)
repeats the step until it has the length wanted. The trajectory does not change.

# Example

```jldoctest
julia> using WaveTimeSteppers

julia> turn!(rate, u, t) = (rate[1] = -u[2]; rate[2] = u[1]);

julia> rotation = SemilinearProblem(turn!);

julia> u = [1.0, 0.0];

julia> stepper = TimeStepper(rotation, u; method = LawsonVerner(8));

julia> step!(u, stepper, 0.2);

julia> interpolate!(similar(u), stepper, 0.1) ≈ [cos(0.1), sin(0.1)]
true
```
"""
function interpolate!(out, s::TimeStepper, t::Real)
    iszero(s.last_step) && throw(ArgumentError("take a step before calling interpolate!"))
    separate(out)
    same_grid(out, s.trial) || throw(DimensionMismatch("the array for the result does not have the form of the state given to TimeStepper"))
    m = Moment(oftype(s.start, t))
    same_time(s, m, s.time) && return copy_state!(out, s.right)
    same_time(s, m, s.previous) && return copy_state!(out, s.left)
    s.kick === nothing || throw(ArgumentError(
        "with a random forcing the state is known at the ends of the steps only (t = $(s.previous.t) and $(current_time(s)))"))
    0 < (m - s.previous) / s.last_step < 1 || throw(DomainError(t,
        "the time lies outside the last step, from $(s.previous.t) to $(current_time(s))"))
    return step_inside!(out, s, m)
end

# Two times are the same when the clock shows them alike, or when only the rounding errors of the numbers given
# separate them, which are small against the step h.
same_time(s::TimeStepper, a, b, h = s.last_step) =
    a.t == b.t || abs(a - b) <= min(2 * eps(max(abs(s.start), abs(a.t))), abs(h) / 1000)

# The state at the time m inside the last step. What a relaxation learns here about the rounding error of the energy is
# forgotten, so that a run takes the same steps whether its states are looked at or not.
function step_inside!(out, s::TimeStepper, m)
    t, h = StepTimes(s.previous.t, m.t), oftype(s.last_step, m - s.previous)
    known = s.energy_rounding
    try
        trial!(s.trial, nothing, s.kernel, s.problem, s.left, t, h, false)
        finite_state(s.trial) || throw(DomainError(t.last,
            "the state at t = $(t.last), inside the last step, holds infinite or undefined values; take shorter steps"))
        isfinite(first(settle!(s, s.method, s.left, t, h; land = true, keep = false))) || throw(DomainError(t.last, unsolved_energy(h, t.first)))
        return copy_state!(out, s.trial)
    finally
        s.energy_rounding = known
    end
end
