# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    phase_ratio(u, problem, t = 0)

Estimate whether the force `N` turns with the free waves of a [`SemilinearProblem`](@ref)
or goes its own way, for the state `u` at the time `t`. The result is the number

```text
|N′ − L N| / |N′|,
```

where `N′` is the rate at which `N(u, t)` changes along the motion, found from two
evaluations of `N`. In a step of length `h`, a wave of frequency `ω` under a force of
frequency `ν` asks a Lawson method ([Lawson (1967)](@cite:Lawson1967)) to follow the phase `(ω − ν)h`, and an exponential
method ([Hochbruck and Ostermann (2010)](@cite:Hochbruck2010)) to follow `νh` (see also [Yang et al. (2021)](@cite:Yang2021c) on resonant free-wave forcing). The number is the quotient of these two phases, for all waves
together. It is 0 for a force that turns with each undamped wave, 1 for a changing force
without a linear part, and infinite for a force that stands still, as in a wave at rest.

When the number is below one, take [`LawsonDP54`](@ref). Above one the number alone does
not decide, see [`WaveTimeSteppers`](@ref). Take `u` from a typical moment of the run. The
force of a wave released from rest hardly changes at first, and the number is then far too
large. Work in double precision. In single precision the rounding errors of the short waves
can decide the number.

Each field counts relative to the force on it. Two fields coupled by [`PairLinear`](@ref)
count together, by the action of their waves, so that their units do not matter. The modes
of such a pair in which `b` or `c` vanishes are left out, as the mean in waves on water.
The state `u` is not changed.

# Example

A wave of frequency 3 under a force of frequency 1:

```jldoctest
julia> using WaveTimeSteppers

julia> force!(rate, u, t) = (rate .= cis(-t));

julia> forced = SemilinearProblem(force!, DiagonalLinear(-3im));

julia> round(phase_ratio([0.5 + 0.0im], forced); digits = 3)
2.0
```
"""
function phase_ratio(u, problem::SemilinearProblem, t::Real = 0)
    T = real_type(u)
    separate(u)
    L = adapt_linear(problem.linear, u)
    start = clock_type(T)(t)
    force, later, turn = new_state(u), new_state(u), new_state(u)
    problem.nonlinear!(force, u, start)
    velocity = add_linear!(copy_state!(later, force), true, L, u)               # u′ = L u + N
    size, speed, first_force = wave_sizes(L, u), wave_sizes(L, velocity), wave_sizes(L, force)
    any(!iszero, size) || throw(ArgumentError("phase_ratio needs a state that is not zero; give a typical state of the run"))
    # Follow the motion until the state, or what the force alone makes of it, has changed in half of its digits. The force counts
    # because L u + N can vanish while N changes. The clock at a late time knows only some lengths, so take the length it knows.
    pace = minimum(map((x, v, f) -> iszero(x) ? T(Inf) : x / max(v, f), size, speed, first_force))
    isinf(pace) && (pace = one(T))
    small = sqrt(eps(T))
    finish = start + max(small * pace, eps(start))
    h = T(finish - start)
    0 < h <= sqrt(small) * pace || throw(ArgumentError("phase_ratio needs a finite N(u, t) and a time t near the origin of the clock"))
    each_field((x, v, y) -> (x .= y .+ h .* v), turn, velocity, u)
    problem.nonlinear!(later, turn, finish)
    last_force = wave_sizes(L, later)
    all(isfinite, last_force) || throw(ArgumentError("phase_ratio needs a finite N(u, t) shortly after the given state"))
    each_field((x, y) -> (x .-= y), later, force)                               # h N′
    add_linear!(copy_state!(turn, later), -h, L, force)                         # h (N′ − L N)
    relative(v) = norm(map((x, f, g) -> iszero(f) && iszero(g) ? f : x / max(f, g), wave_sizes(L, v), first_force, last_force))
    top = relative(turn)
    return iszero(top) ? zero(T) : T(top / relative(later))
end

# One size for each field. For a coupled pair there is one size for both fields, the square root of √|c/b| |x|² + √|b/c| |y|²,
# which is the action of its waves.
wave_sizes(::DiagonalLinear, v) = map(norm, components(v))
function wave_sizes(L::PairLinear, v)
    weight = wave_weight.(L.b, L.c)
    any(!iszero, weight) || return map(norm, components(v))
    x, y = components(v)
    return (hypot(norm(weight .* x), norm(wave_weight.(L.c, L.b) .* y)), map(norm, other_fields(v))...)
end
wave_weight(b, c) = iszero(b) || iszero(c) ? zero(abs(c)) : sqrt(sqrt(abs(c)) / sqrt(abs(b)))
