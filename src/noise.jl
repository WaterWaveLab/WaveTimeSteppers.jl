# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WhiteNoise(σ)
    WhiteNoise(σ₁, σ₂, rest...)

A random forcing, white in time: the equation becomes

    du = (L u + N(u, t)) dt + σ dW.

The amplitude `σ` is a number or an array of the shape of the field, zero where nothing is
forced. Each entry has its own Brownian motion, complex for a complex field
with `E|W(t)|² = t`, so that forcing alone raises the mean of `Σ|u_k|²` at the
rate `Σ |σ_k|²`. With a [`DiagonalLinear`](@ref) part, give one amplitude per
field in order. Unforced fields at the end may be omitted. The fields are
forced independently. With a [`PairLinear`](@ref) part, `(σ₁, σ₂)` is a
column and both fields feel the same Brownian motion. For example,
a random pressure on the free surface, which enters the equation of `ψ`, is
`WhiteNoise(0, σ)`.

In each step of length `h` the state receives two independent random increments,
one before the motion and one after it. Seen at the end of the step their
covariances add up to the exact one for the linear part,

    C(h) = ∫₀ʰ exp(sL) σ σ* exp(sL)* ds,

that is `|σ|² h φ₁(2h Re λ)` for one rate `λ` ([Jentzen and Kloeden (2009)](@cite:Jentzen2009), p. 653,
for real rates; see also [Gardiner (2004)](@cite:Gardiner2004), pp. 106 to 107, for the exact
Ornstein–Uhlenbeck variance).
For `N = 0` a method that integrates `L` exactly therefore gives the exact
statistics at the step ends. For a smooth nonlinear problem with an exact linear step,
the error in the mean of a smooth observable is generally of order `h²`
and would be of order `h` if the whole increment came at the end (weak convergence
analysis of [Talay and Tubaro (1990)](@cite:Talay1990) and symmetric splittings of
[Leimkuhler and Shang (2015)](@cite:Leimkuhler2015)). Use a one-step method without relaxation and take equal
steps forward in time. Give the generator of random numbers to
[`evolve!`](@ref) or [`TimeStepper`](@ref) as `rng`.

In the half spectrum of a real field, set `σ = 0` at the mean and at the
highest wavenumber of an even grid, whose coefficients must remain real.
Over a rectangle do so for every coefficient with one of these two values
of `k_x`, since the array holds the conjugate of each of them as well.

# Example

Forcing and damping balance when the mean of `|u|²` is `σ²/(2γ)`, here one:

```jldoctest
julia> using WaveTimeSteppers, Random

julia> zero!(rate, u, t) = fill!(rate, 0);

julia> sea = SemilinearProblem(zero!, DiagonalLinear(-0.5 - 2.0im);
                               noise = WhiteNoise(1.0));

julia> u = zeros(ComplexF64, 100_000);

julia> evolve!(u, sea, 20.0; step = 1.0, method = LawsonRK4(),
              rng = Xoshiro(1));

julia> isapprox(sum(abs2, u) / length(u), 1; atol = 0.02)
true
```
"""
struct WhiteNoise{S<:Tuple}
    amplitudes::S
    function WhiteNoise(amplitudes::Union{Nothing,Number,AbstractArray{<:Number}}...)
        isempty(amplitudes) && throw(ArgumentError("WhiteNoise needs an amplitude"))
        return new{typeof(amplitudes)}(amplitudes)
    end
end

adapt_noise(::Nothing, linear, u) = nothing
function adapt_noise(noise::WhiteNoise, linear, u)
    fields = components(u)
    m, n = length(noise.amplitudes), length(fields)
    m <= n || throw(ArgumentError("WhiteNoise has $m amplitudes, and the state has only $n fields"))
    linear isa PairLinear && (m != 2 || any(isnothing, noise.amplitudes)) && throw(ArgumentError(
        "with a PairLinear part, WhiteNoise(σ₁, σ₂) takes the amplitudes on both fields; the second alone is WhiteNoise(0, σ)"))
    return WhiteNoise(ntuple(i -> i <= m ? rate_like(noise.amplitudes[i], fields[i]) : nothing, n)...)
end

# The two random increments of one step, with their amplitudes for the current h, and storage for the normal numbers.
mutable struct Kick{T,F,X}
    before::F
    after::F
    normals::X
    h::T
end
# The lower triangular factor of a 2 × 2 covariance.
struct Factor{S}
    a::S
    c::S
    d::S
end

make_kick(::Nothing, linear, u) = nothing
function make_kick(noise::WhiteNoise, L::DiagonalLinear, u)
    normals = map((σ, x) -> σ === nothing ? nothing : normal_storage(x), noise.amplitudes, components(u))
    halves = map(σ -> σ === nothing ? nothing : similar(σ), noise.amplitudes)       # the same before and after
    return Kick(halves, halves, normals, real_type(u)(NaN))
end
function make_kick(noise::WhiteNoise, L::PairLinear, u)
    x, y = components(u)
    S = promote_type(eltype(L.a), eltype(noise.amplitudes[1]), eltype(noise.amplitudes[2]))
    return Kick(similar(x, Factor{S}), similar(x, Factor{S}), (normal_storage(x), normal_storage(y)), real_type(u)(NaN))
end

# Normal numbers are drawn in single or double precision, also for a state of higher precision.
function normal_storage(x)
    F = real(eltype(x)) === Float32 ? Float32 : Float64
    return similar(x, eltype(x) <: Complex ? Complex{F} : F)
end

# With one rate λ the free motion turns the increment, which has no preferred phase, and multiplies its variance by
# e = exp(2h Re λ). Two equal variances V with eV + V = C(h) = σ² h (e − 1)/(2h Re λ) are V = σ² h tanh(x)/2x, x = h Re λ.
function prepare_kick!(k::Kick, noise, L::DiagonalLinear, h)
    k.h = oftype(k.h, NaN)
    map((s, σ, λ) -> (s === nothing || standard_deviation!(s, σ, λ, h); nothing), k.before, noise.amplitudes, L.rates)
    for s in k.before
        s === nothing && continue
        all(isfinite, s) || throw(DomainError(h, "the stochastic increment standard deviation is infinite or undefined for step h = $h"))
    end
    k.h = h
    return k
end
standard_deviation!(s, σ, ::Nothing, h) = (s .= σ .* (sqrt(h) / sqrt(oftype(h, 2))))
standard_deviation!(s, σ, λ, h) = (s .= σ .* half_deviation.(h, real.(λ)))
@inline function half_deviation(h, ν)
    T = typeof(h)
    two = sqrt(T(2))
    iszero(h) && return zero(T)
    isnan(ν) && return T(NaN)
    a = abs(ν)
    iszero(a) && return sqrt(h) / two
    isinf(a) && return zero(T)
    x = h * a
    iszero(x) && return sqrt(h) / two
    if !isfinite(x)
        # Finite h and ν whose product overflows: tanh(h |ν|) = 1, so √(tanh(x)/(2|ν|)) = 1 / (√2 √|ν|).
        return inv(two * sqrt(a))
    end
    if x <= one(T)
        return (sqrt(h) * sqrt(tanh(x) / x)) / two
    end
    return sqrt(tanh(x)) / (two * sqrt(a))
end

@inline finite_factor(f::Factor) = isfinite(f.a) && isfinite(f.c) && isfinite(f.d)
function prepare_kick!(k::Kick, noise, L::PairLinear, h)
    k.h = oftype(k.h, NaN)
    σ₁, σ₂ = noise.amplitudes
    k.before .= first_factor.(L.a, L.b, L.c, L.d, σ₁, σ₂, h)
    k.after .= second_factor.(L.a, L.b, L.c, L.d, σ₁, σ₂, h)
    (all(finite_factor, k.before) && all(finite_factor, k.after)) ||
        throw(DomainError(h, "the stochastic increment standard deviation is infinite or undefined for step h = $h"))
    k.h = h
    return k
end

function add_noise!(u, amplitudes, k::Kick, rng)
    map(ξ -> (ξ === nothing || randn!(rng, ξ); nothing), k.normals)
    return apply_kick!(u, amplitudes, k.normals)
end
function apply_kick!(u, factors::Tuple, normals)
    map((x, s, ξ) -> (s === nothing || (x .+= s .* ξ); nothing), components(u), factors, normals)
    return u
end
function apply_kick!(u, factors::AbstractArray{<:Factor}, (ξ, ζ))
    x, y = components(u)
    x .+= upper_part.(factors, ξ)
    y .+= lower_part.(factors, ξ, ζ)
    return u
end
@inline upper_part(F::Factor, ξ) = F.a * ξ
@inline lower_part(F::Factor, ξ, ζ) = F.c * ξ + F.d * ζ

# For a pair the increment before the motion has the covariance
#
#     C₁ = ½ ∫₀ʰ exp(−sM) σσ* exp(−sM)* ds,   M = L + 2Γ,
#
# where Γ ⩾ 0 is the strongest damping of the pair. This is half the forcing of a short step, turned back by the free
# motion, and less of a long one, for which exp(−sM) decays. After the motion comes the rest, C₂ = C(h) − exp(hL) C₁ exp(hL)*.
# It is the integral of C(h) with the weight 1 − ½ exp(−4Γ(h − s)), and therefore at least one half of C(h).
function first_covariance(a, b, c, d, σ₁, σ₂, h)
    Γ = max(zero(h), -first(pair_growth(a, b, c, d)))
    p, q, r = noise_covariance(-a - 2Γ, -b, -c, -d - 2Γ, σ₁, σ₂, h)
    return p / 2, q / 2, r / 2
end
function second_covariance(a, b, c, d, σ₁, σ₂, h)
    E = pair_block(Exponential(one(h)), h, a, b, c, d)
    return noise_covariance(a, b, c, d, σ₁, σ₂, h) .- carried(E, first_covariance(a, b, c, d, σ₁, σ₂, h)...)
end
first_factor(args...) = triangular_factor(first_covariance(args...)...)
second_factor(args...) = triangular_factor(second_covariance(args...)...)

function triangular_factor(p, q, r)
    l = sqrt(max(p, zero(p)))
    m = iszero(l) ? zero(q) : q / l
    return Factor(oftype(q, l), m, oftype(q, sqrt(max(r - abs2(m), zero(r)))))
end

# The covariance C(h) for the matrix M = [a b; c d] and the column (σ₁, σ₂), as (C₁₁, C₂₁, C₂₂).
# On a short time t it is the power series of the solution of C′ = MC + CM* + σσ*. The identity
# C(2t) = C(t) + exp(tM) C(t) exp(tM)* then doubles the time and adds only positive matrices.
@inline function noise_covariance(a, b, c, d, σ₁, σ₂, h)
    T = typeof(h)
    size, t, doublings = h * max(abs(a) + abs(b), abs(c) + abs(d)), h, 0
    unit = one(promote_type(typeof(a), typeof(b), typeof(c), typeof(d)))
    isfinite(size) || return T(NaN), T(NaN) * unit * σ₂ * conj(σ₁), T(NaN)
    while 4size > one(T)
        size, t, doublings = size / 2, t / 2, doublings + 1
    end
    x, y, z = t * abs2(σ₁), t * (σ₂ * conj(σ₁)), t * abs2(σ₂)
    y = y * unit
    p, q, r = x, y, z
    n, bound = 1, one(T)
    while 64bound > eps(T)
        n += 1
        bound *= (one(T) / 2) / n
        x, y, z = 2real(a * x + b * y), c * x + d * y + conj(a) * y + conj(b) * z, 2real(c * conj(y) + d * z)
        x, y, z = x * (t / n), y * (t / n), z * (t / n)
        p, q, r = p + x, q + y, r + z
    end
    for _ in 1:doublings
        p, q, r = (p, q, r) .+ carried(pair_block(Exponential(one(T)), t, a, b, c, d), p, q, r)
        t *= 2
    end
    return p, q, r
end
# The covariance E C E* of a random vector of covariance C after the motion E.
@inline function carried(E, p, q, r)
    u, v = E.a * p + E.b * q, E.a * conj(q) + E.b * r              # the matrix E C
    w, s = E.c * p + E.d * q, E.c * conj(q) + E.d * r
    return real(u * conj(E.a) + v * conj(E.b)), w * conj(E.a) + s * conj(E.b), real(w * conj(E.c) + s * conj(E.d))
end
