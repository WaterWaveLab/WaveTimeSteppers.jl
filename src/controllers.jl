# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The choice of the next step from the error estimates of the last steps. With the measured error err_n,
# relative to the tolerance, and p the power of h in the estimate, each law gives the factor
# h_{n+1}/h_n (Söderlind 2003, Eq. (18), p. 7; Söderlind and Wang 2006, Eq. (4)).

abstract type StepController end

"""
    SteadyController()

Keep the length of the step while it is about right, and otherwise move it at once.
The last error suggests the length `0.9 hₙ errₙ^(−1/p)`, as for the [`ElementaryController`](@ref).
If this lies between `0.95 hₙ` and `1.2 hₙ`, the next step has the length `hₙ` again.

The default for an equation with a linear part. A new length needs new functions of `hL`,
which can cost more than the step itself. Holding the step in this way is recommended by [Hairer and Wanner (1996)](@cite:Hairer1996), p. 124, between the limits 1 and 1.2, and by [Whalen et al. (2015)](@cite:Whalen2015), p. 583,
between 1 and 1.25 (see [Söderlind and Wang (2006)](@cite:Soderlind2006), pp. 229 to 232, for the effect of dead-zone cut-outs on computational stability).

# Example

A wave whose force never changes its size needs few lengths. The first steps grow towards the
right one, and the last step ends the run:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, u, t) = (rate .= -im .* abs2.(u) .* u);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> function lengths(controller)
           times = Float64[]
           watch(u, t) = push!(times, t)
           evolve!([1.0 + 0.0im], wave, 100.0; controller, observe = watch)
           return length(unique(round.(diff(times); sigdigits = 6)))
       end;

julia> lengths(SteadyController()) < lengths(ElementaryController())
true
```
"""
struct SteadyController <: StepController end

"""
    ElementaryController()

The classical law `hₙ₊₁ = 0.9 hₙ errₙ^(−1/p)`, from the last error alone ([Söderlind (2003)](@cite:Soderlind2003), Table I, p. 7).
This deadbeat rule is standard in explicit Runge–Kutta codes ([Hairer et al. (1993)](@cite:Hairer1993a), Eq. (4.13), p. 168; [Söderlind and Wang (2006)](@cite:Soderlind2006), Table 1, p. 231). Here and in the other laws, `errₙ` is the estimated error relative to the
tolerance. The estimate shrinks like `hᵖ`, where `p` is one more than the lower
of the two orders of the pair. For the pairs of this library `p` is the order of
the method.

# Example

On a pendulum that nearly turns over it takes fewer steps than the default law,
and has more of them rejected:

```jldoctest
julia> using WaveTimeSteppers

julia> swing!(rate, u, t) = (rate[1] = u[2]; rate[2] = -sin(u[1]));

julia> pendulum = SemilinearProblem(swing!);

julia> run(controller) = evolve!([0.0, 1.9], pendulum, 50.0; controller);

julia> a, b = run(ElementaryController()), run(PIController());

julia> a.accepted < b.accepted, a.rejected > b.rejected
(true, true)
```
"""
struct ElementaryController <: StepController end

"""
    PIController()

The controller PI.4.2 of [Söderlind (2002)](@cite:Soderlind2002), `hₙ₊₁ = 0.9 hₙ errₙ^(−3/(5p)) errₙ₋₁^(1/(5p))`,
the default for an equation without linear part. Proportional–integral controllers of this kind were introduced by [Gustafsson et al. (1988)](@cite:Gustafsson1988), Eq. (9), p. 276, and summarised in [Söderlind and Wang (2006)](@cite:Soderlind2006), Eq. (4) and Table 1, pp. 230 to 231. It reacts more smoothly than the [`ElementaryController`](@ref).

# Example

On a pendulum that nearly turns over it has fewer steps rejected:

```jldoctest
julia> using WaveTimeSteppers

julia> swing!(rate, u, t) = (rate[1] = u[2]; rate[2] = -sin(u[1]));

julia> pendulum = SemilinearProblem(swing!);

julia> run(controller) = evolve!([0.0, 1.9], pendulum, 50.0; controller);

julia> run(PIController()).rejected < run(ElementaryController()).rejected
true
```
"""
struct PIController <: StepController end

"""
    H211b()

The digital filter H211b of [Söderlind (2003)](@cite:Soderlind2003), Eq. (31), p. 13, with `b = 4`,
`hₙ₊₁ = 0.9 hₙ (errₙ errₙ₋₁)^(−1/(4p)) (hₙ/hₙ₋₁)^(−1/4)`, for step sequences
that vary smoothly (see also [Söderlind and Wang (2006)](@cite:Soderlind2006), Table 1, p. 231).

# Example

On a pendulum that nearly turns over it has fewer steps rejected than the
classical law:

```jldoctest
julia> using WaveTimeSteppers

julia> swing!(rate, u, t) = (rate[1] = u[2]; rate[2] = -sin(u[1]));

julia> pendulum = SemilinearProblem(swing!);

julia> run(controller) = evolve!([0.0, 1.9], pendulum, 50.0; controller);

julia> run(H211b()).rejected < run(ElementaryController()).rejected
true
```
"""
struct H211b <: StepController end

"""
    H211PI()

The digital filter H211PI of [Söderlind (2003)](@cite:Soderlind2003), p. 17 and Table III, p. 24,
`hₙ₊₁ = 0.9 hₙ (errₙ errₙ₋₁)^(−1/(6p))`, which gives the last two errors equal weight (see also the unified recursion in [Söderlind and Wang (2006)](@cite:Soderlind2006), Eq. (4), p. 230).

# Example

On a pendulum that nearly turns over it has fewer steps rejected than the
classical law:

```jldoctest
julia> using WaveTimeSteppers

julia> swing!(rate, u, t) = (rate[1] = u[2]; rate[2] = -sin(u[1]));

julia> pendulum = SemilinearProblem(swing!);

julia> run(controller) = evolve!([0.0, 1.9], pendulum, 50.0; controller);

julia> run(H211PI()).rejected < run(ElementaryController()).rejected
true
```
"""
struct H211PI <: StepController end

# A new length needs new functions of hL when there is a linear part.
default_controller(linear) = has_linear(linear) ? SteadyController() : PIController()

# `ratio` is h_n/h_{n−1}. The elementary law serves at the start, for a repeated step and after a step cut short.
step_factor(::Union{ElementaryController,SteadyController}, e, previous, ratio, p) = e^(-1 / oftype(e, p))
function step_factor(controller, e, previous, ratio, p)
    isfinite(previous) || return step_factor(ElementaryController(), e, previous, ratio, p)
    return filtered_factor(controller, e, previous, ratio, oftype(e, p))
end
filtered_factor(::PIController, e, previous, ratio, p) = (previous / e^3)^(1 / 5p)
filtered_factor(::H211PI, e, previous, ratio, p) = (e * previous)^(-1 / 6p)
filtered_factor(::H211b, e, previous, ratio, p) = (e * previous)^(-1 / 4p) * ratio^(-1 / oftype(e, 4))

# Whether the step keeps its length although the law, with the safety factor, proposes to multiply it by `factor`. The error
# wavers a little, so that the lower limit 0.95 avoids most of the changes left. It stays below the tolerance, since the aim
# is a step 0.9 times the longest one allowed.
holds(::StepController, factor) = false
holds(::SteadyController, factor) = oftype(factor, 19) / 20 <= factor <= oftype(factor, 6) / 5

# The largest error over all entries of all fields, relative to atol + rtol max(|u|, |v|).
function scaled_error(err, u, v, atol::Tuple, rtol)
    worst = map((d, a, b, floor) -> largest(relative_square, d, a, b, floor, rtol),
                components(err), components(u), components(v), atol)
    return sqrt(reduce(max, worst))
end
# The square, since the modulus of a complex number is slow to compute: here it is needed once. Where the squares leave the
# range of the normal numbers the moduli are compared, and where the tolerance leaves it everything is scaled first.
@inline function relative_square(d, a, b, floor, rtol)
    iszero(d) && return zero(rtol)
    p, q = abs2(a), abs2(b)
    larger = !is_normal(max(p, q)) ? max(abs(a), abs(b)) : p > q ? abs(a) : p < q ? abs(b) : max(abs(a), abs(b))
    tolerance = floor + rtol * larger
    is_normal(tolerance) && return abs2(d / tolerance)
    scale = max(floor, largest_part(a), largest_part(b))
    iszero(scale) && return oftype(rtol, Inf)
    return abs2(d / scale / (floor / scale + rtol * max(abs(a / scale), abs(b / scale))))
end
@inline largest_part(x) = max(abs(real(x)), abs(imag(x)))
@inline is_normal(x) = floatmin(x) <= x <= floatmax(x)
@inline largest(f::F, arrays::Vararg{Any,N}) where {F,N} = maximum(Broadcast.instantiate(Broadcast.broadcasted(f, arrays...)))

# The absolute tolerance of each field: a number for all, one number per field, or `nothing` for the
# default, one hundredth of rtol times the size of the field, which takes account of the other field of a pair over the
# given duration.
function tolerances(atol, L, u, rtol::T, duration) where {T}
    fields = components(u)
    if atol === nothing
        sizes = map(x -> T(x), field_sizes(L, u, abs(T(duration))))
        k = findfirst(iszero, sizes)
        k === nothing || iszero(rtol) || throw(ArgumentError(
            "field $k of the state is zero, so that its size gives no absolute tolerance; " *
            "give atol = " * (length(fields) == 1 ? "a, a number" : "($(join(("a" * sub(i) for i in eachindex(fields)), ", "))), one number for each field") *
            ", in the units of the field"))
        values = map(s -> rtol * s / 100, sizes)
    elseif atol isa Real
        values = map(_ -> T(atol), fields)
    else
        length(atol) == length(fields) || throw(ArgumentError(
            "atol is a number, or one number for each of the $(length(fields)) fields of the state (got $(length(atol)))"))
        values = ntuple(i -> T(atol[i]), length(fields))
    end
    isfinite(rtol) && rtol >= 0 && all(a -> isfinite(a) && a >= 0, values) && rtol + minimum(values) > 0 ||
        throw(ArgumentError("the tolerances must be finite and nonnegative, and when rtol is zero each field needs a positive atol (got rtol = $rtol, atol = $values)"))
    return values
end
sub(i) = join(Char(0x2080 + d) for d in reverse(digits(i)))

field_sizes(L, u, duration) = map(x -> maximum(abs, x), components(u))
# In a linear wave at rest one field of the pair vanishes for an instant only. The motion then brings x to at
# most |b y|/ω, and y to |c x|/ω, where ω is the frequency of the wave, and to less with damping. In a time τ
# shorter than 1/ω it brings them to |b y| τ and |c x| τ: a mean level under a weak friction moves so slowly.
function field_sizes(L::PairLinear, u, duration)
    x, y = components(u)
    return (largest(first_amplitude, x, y, L.a, L.b, L.c, L.d, duration), largest(second_amplitude, x, y, L.a, L.b, L.c, L.d, duration),
            map(z -> maximum(abs, z), other_fields(u))...)
end
@inline first_amplitude(x, y, a, b, c, d, τ) = max(abs(x), abs(b * y) * pair_time(a, b, c, d, τ))
@inline second_amplitude(x, y, a, b, c, d, τ) = max(abs(y), abs(c * x) * pair_time(a, b, c, d, τ))
# The time 1/ω, at most τ. It comes without cancellation, so that it stays bounded at the critical damping, where the
# two eigenvalues meet.
@inline pair_time(a, b, c, d, τ) = min(τ, inv(sqrt(max(abs(b * c), abs2(a - d) / 4, abs2(a + d) / 4))))
