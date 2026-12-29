# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    phi(j, z)

Evaluate the function `φⱼ` of exponential integrators for a nonnegative
integer `j` and a real or complex number `z`, where

    φ₀(z) = exp(z),   φⱼ₊₁(z) = (φⱼ(z) − 1/j!) / z,   φⱼ(0) = 1/j!

([Hochbruck and Ostermann (2010)](@cite:Hochbruck2010), Eqs. (2.10) and (2.11)).

For positive `j` the power series serves for `|z| ⩽ j`, where the direct recurrence would lose
digits by cancellation (compare [Kassam and Trefethen (2005)](@cite:Kassam2005), Table 2.1 and Eqs. (2.5) to (2.7), pp. 1219 to 1220, who address the same cancellation with contour integrals), and the recurrence serves for larger `|z|`. For non-finite arguments,
real `+Inf` returns `+Inf`, real `-Inf` and complex `-Inf + i y` with finite `y` return
zero, and all other non-finite inputs return `NaN`.

# Example

```jldoctest
julia> using WaveTimeSteppers

julia> phi(1, 0.0), phi(2, 0.0)
(1.0, 0.5)

julia> phi(1, -2.0) ≈ (1 - exp(-2)) / 2
true
```
"""
function phi(j::Integer, z::Number)
    j >= 0 || throw(ArgumentError("the index j of φ_j must be nonnegative (got j = $j)"))
    x = float(z)
    jj = Int(j)
    if !isfinite(x)
        if x isa Real && isinf(x)
            return x > 0 ? oftype(x, Inf) : zero(x)
        elseif x isa Complex && isinf(real(x)) && real(x) < 0 && isfinite(imag(x))
            return zero(x)
        end
        R = real(typeof(x))
        return x isa Complex ? complex(R(NaN), R(NaN)) : R(NaN)
    end
    value = phi_value(jj, x)
    if !isfinite(value)
        if x isa Union{BigFloat, Complex{BigFloat}}
            # When exp(x) overflows BigFloat while exp(x)/x^j stays representable, evaluate via log scaling.
            if jj >= 1 && real(x) > 0
                ax = abs(x)
                scaled = exp(x - jj * log(ax)) * (ax / x)^jj
                isfinite(scaled) && return oftype(value, scaled)
            end
            return value
        end
        return oftype(value, phi_value(jj, big(x)))      # exp(z) overflows before φⱼ(z)
    end
    return value
end

# These functions hold no message and no allocation, so that they also run on a graphics card.
@inline function phi_value(j::Int, z)
    R = real(typeof(z))
    j == 0 && return exp(z)
    if abs2(z) <= j^2
        total, term, m = one(z), one(z), j         # the series of j! φ_j, whose terms can be squared without underflow
        while abs2(term) > eps(R)^2 * abs2(total)
            m += 1
            term *= z / m
            total += term
        end
        for i in 2:j
            total /= i
        end
        return total
    end
    e = exp(z)
    δ = e - 1
    if z isa Complex && abs2(δ) < R(0.0625)
        δ = complex((expm1(2 * real(z)) - imag(e)^2) / (1 + real(e)), imag(e))
    end
    value, c = δ / z, one(R)      # c = 1/(i-1)!
    for i in 2:j
        value = (value - c) / z
        c /= i
    end
    return value
end

# A step needs φ₀ through φ₃ (or through φ₄ for the fifth-order exponential pairs) at the same argument.
# Near zero start at the highest index and work downwards. Keep exp(z) itself for the propagation of linear waves.
# At radius 11/8 the tails after 12 and 18 terms are below 4e-11 and 7e-18 for φ₃, and below 3e-12 and 3e-19 for φ₄.
# Other precisions use the series stopping test above.
const SERIES_RADIUS = 1.375f0
const PHI3_32 = ntuple(i -> inv(Float32(factorial(i + 2))), 12)
const PHI3_64 = ntuple(i -> inv(Float64(factorial(i + 2))), 18)
const PHI4_32 = ntuple(i -> Float32(1 // factorial(big(i + 3))), 12)
const PHI4_64 = ntuple(i -> Float64(1 // factorial(big(i + 3))), 18)
@inline phi3_series(z::Union{Float32,ComplexF32}) = evalpoly(z, PHI3_32)
@inline phi3_series(z::Union{Float64,ComplexF64}) = evalpoly(z, PHI3_64)
@inline phi3_series(z) = phi_value(3, z)
@inline phi4_series(z::Union{Float32,ComplexF32}) = evalpoly(z, PHI4_32)
@inline phi4_series(z::Union{Float64,ComplexF64}) = evalpoly(z, PHI4_64)
@inline phi4_series(z) = phi_value(4, z)

@inline function phi_values(z)
    e = exp(z)
    half = one(real(z)) / 2
    if abs2(z) <= SERIES_RADIUS^2
        c = phi3_series(z)
        b = z * c + half
        return e, z * b + 1, b, c
    end
    r = z isa Complex && iszero(real(z)) ? complex(zero(real(z)), -inv(imag(z))) : inv(z)
    # Near a nonzero multiple of 2πi, use |e|² = exp(2 Re z) to
    # recover Re(e) − 1 without subtracting two nearly equal numbers.
    δ = e - 1
    if z isa Complex && abs2(δ) < 0.0625f0
        δ = complex((expm1(2real(z)) - imag(e)^2) / (1 + real(e)), imag(e))
    end
    a = δ * r
    b = (a - 1) * r
    return e, a, b, (b - half) * r
end

@inline function phi_values5(z)
    e = exp(z)
    half = one(real(z)) / 2
    sixth = one(real(z)) / 6
    if abs2(z) <= SERIES_RADIUS^2
        d = phi4_series(z)
        c = z * d + sixth
        b = z * c + half
        return e, z * b + 1, b, c, d
    end
    r = z isa Complex && iszero(real(z)) ? complex(zero(real(z)), -inv(imag(z))) : inv(z)
    δ = e - 1
    if z isa Complex && abs2(δ) < 0.0625f0
        δ = complex((expm1(2real(z)) - imag(e)^2) / (1 + real(e)), imag(e))
    end
    a = δ * r
    b = (a - 1) * r
    c = (b - half) * r
    return e, a, b, c, (c - sixth) * r
end

# W(z) = 3φ₃(z) − φ₂(z) = z (3φ₄(z) − φ₃(z)), without small-z or large-z cancellation.
struct DefectW end
@inline function (::DefectW)(z)
    if abs2(z) <= SERIES_RADIUS^2
        d = phi4_series(z)
        c = z * d + one(real(z)) / 6
        return z * (3d - c)
    end
    _, _, b, c = phi_values(z)
    return 3c - b
end

# For a 2 × 2 matrix W with W² = y I, every function of x I + W has the form E I + O W, and
# `phi_pair(j, x, y, D)` returns the numbers (E, O) of φ_j. The eigenvalues are x ± √y. The determinant
# D = x² − y is given apart, since x² and y may agree in all their digits.
@inline exp_pair(x, y, D) = first(exp_pair(x, y, D, nothing))
@inline phi_pair(j::Int, x, y, D) = j == 0 ? exp_pair(x, y, D) : only(phi_values(x, y, D, j))

# With no index, prepare the four functions together. Val(5) adds φ₄, DefectW prepares 3φ₃ − φ₂,
# and an integer index requests one φ_j.
@inline phi_values(::Nothing, z) = phi_values(z)
@inline phi_values(::Val{5}, z) = phi_values5(z)
@inline phi_values(f::DefectW, z) = (f(z),)
@inline phi_values(j::Int, z) = (phi_value(j, z),)

# With W supplied, form the entries while the two spectral values are
# still available. Otherwise return only the coefficients of I and W.
@inline assemble(::Nothing, E, O) = (E, O)
@inline project(::Nothing, r) = (p, q) -> ((p + q) / 2, (p - q) / (2r))

@inline function phi_values(x, y, D, j = nothing, W = nothing)
    if isreal(x) && isreal(y) && real(y) < 0 && (W === nothing || isreal(W.δ))
        ω = sqrt(-real(y))
        if iszero(x) || 4ω >= max(one(ω), abs(x) / 2)
            # The two eigenvalues are conjugate.
            v = phi_values(j, complex(real(x), ω))
            return map(p -> assemble(W, oftype(x, real(p)), oftype(x, imag(p) / ω)), v)
        end
        radius = sqrt(max(real(D), zero(ω)))
    else
        r = sqrt(y)
        if 4abs(r) >= max(one(real(x)), abs(x) / 2)
            λ, μ = eigenvalues(x, r, D)
            return map(project(W, r), phi_values(j, λ), phi_values(j, μ))
        end
        radius = max(abs(x + r), abs(x - r))
    end
    # Close or equal eigenvalues require the recurrence on the block itself.
    e, exponential = exp_pair(x, y, D, W)
    block(v) = assemble(W, v...)
    limit = j isa Int ? j : SERIES_RADIUS
    if radius <= limit
        j isa Int && return (pair_series(j, x, y, radius),)
        lower((e, o), c) = (x * e + y * o + c, e + x * o)
        if j isa DefectW
            d = pair_series(4, x, y, radius)
            c = lower(d, one(real(x)) / 6)
            u, v = 3d[1] - c[1], 3d[2] - c[2]
            return (block((x * u + y * v, u + x * v)),)
        elseif j isa Val{5}
            d = pair_series(4, x, y, radius)
            c = lower(d, one(real(x)) / 6)
            b = lower(c, one(real(x)) / 2)
            return exponential, block(lower(b, 1)), block(b), block(c), block(d)
        end
        c = pair_series(3, x, y, radius)
        b = lower(c, one(real(x)) / 2)
        return exponential, block(lower(b, 1)), block(b), block(c)
    end
    s = y / x
    m = x - s
    higher((e, o), c) = ((e - c - s * o) / m, (o - (e - c) / x) / m)
    if j isa DefectW
        a = higher(e, 1)
        b = higher(a, 1)
        c = higher(b, one(real(x)) / 2)
        return (block((3c[1] - b[1], 3c[2] - b[2])),)
    elseif j isa Val{5}
        a = higher(e, 1)
        b = higher(a, 1)
        c = higher(b, one(real(x)) / 2)
        return exponential, block(a), block(b), block(c), block(higher(c, one(real(x)) / 6))
    elseif j === nothing
        a = higher(e, 1)
        b = higher(a, 1)
        return exponential, block(a), block(b), block(higher(b, one(real(x)) / 2))
    end
    v, f = e, one(real(x))
    for i in 1:j
        v = higher(v, f)
        f /= i
    end
    return (v,)
end

# The eigenvalues x + r and x − r. The smaller one comes from the determinant, and so keeps its digits
# beside a much larger one.
@inline function eigenvalues(x, r, D)
    forward = real(conj(x) * r) >= 0
    large = forward ? x + r : x - r
    small = large isa Complex ? D * inv(large) : D / large
    return forward ? (large, small) : (small, large)
end

# A large absolute gap may still be small beside |x|. Keep the exponential
# block for output and its coefficients for the recurrence in that case.
@inline function exp_pair(x::T, y::T, D::T, W) where {T<:Real}
    y >= 0 && return exp_split(x, sqrt(y), D, W)
    ω = sqrt(-y)
    s, c = sincos(ω)
    e = exp(x)
    v = e * c, e * (s / ω)
    return v, assemble(W, v...)
end
@inline exp_pair(x::S, y::S, D::S, W) where {S<:Complex} = exp_split(x, sqrt(y), D, W)
@inline function exp_split(x, r, D, W)
    if abs(r) <= one(real(typeof(x)))
        e = exp(x)
        v = e * cosh(r), iszero(r) ? e : e * (sinh(r) / r)
        return v, assemble(W, v...)
    end
    λ, μ = eigenvalues(x, r, D)
    p, q = exp(λ), exp(μ)
    return project(nothing, r)(p, q), project(W, r)(p, q)
end

# Σ (xI + W)^m / (m + j)! for eigenvalues of modulus at most ρ ⩽ j, as in `phi_value`. Here (xI + W)^m = pI + qW
# with |p| ⩽ ρ^m and |q| ⩽ m ρ^(m−1).
@inline function pair_series(j, x, y, ρ)
    R = real(typeof(x))
    c = one(R)
    for i in 2:j
        c /= i
    end
    small, bound, ρ = eps(R) * c / (4 * (j + 1)), c, max(ρ, one(R))
    p, q, m = one(x), zero(x), 0
    E, O = c * p, zero(x)
    while bound * (m + 1) > small
        p, q = x * p + y * q, p + x * q
        m += 1
        c /= m + j
        bound *= ρ / (m + j)
        E += c * p
        O += c * q
    end
    return E, O
end
