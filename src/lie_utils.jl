# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using LinearAlgebra: opnorm, SingularException, UpperTriangular

export matrix_exp, cayley_map, commutator, commutator!, dexpinv, dcayinv, hat_so3, vee_so3

function lie_dimension(A)
    size(A, 1) == size(A, 2) || throw(DimensionMismatch(
        "the generator has size $(size(A)), supply a square matrix"))
    return size(A, 1)
end

function lie_pair(A, B)
    n = lie_dimension(A)
    size(B) == (n, n) || throw(DimensionMismatch(
        "the second matrix has size $(size(B)), supply another $n × $n matrix"))
    return n
end

"""
    matrix_exp(A::AbstractMatrix)

Compute the exponential of a finite square matrix, real or complex, returning
a dense floating-point matrix. Multiply a rate matrix by the time interval
before calling. The computation uses scaling and squaring as described by
[Björck (2015)](@cite:Bjorck2015), Section 3.8.4, with a Taylor polynomial
chosen in the input precision. As with any repeated squaring, rounding
errors can grow for large arguments.

```jldoctest
julia> using WaveTimeSteppers

julia> matrix_exp([0.0 -1; 1 0] * (π/2)) ≈ [0 -1; 1 0]
true
```
"""
function matrix_exp(A::AbstractMatrix)
    lie_dimension(A)
    X = Matrix{float(eltype(A))}(A)
    return lie_exp!(similar(X), X, similar(X))
end

# Horner evaluation at (A − μI)/2^s with trace shift μ = tr(A)/n.
# Removing the trace preserves exp(μ) on Jordan blocks and gives det(exp(B)) = 1,
# so opnorm(exp(B), 1) >= 1 by Hadamard's inequality; any collapse detects squaring loss.
function lie_exp!(E, A, work)
    T = real(eltype(E))
    n = size(A, 1)
    n == 0 && return E
    μ = zero(eltype(E))
    @inbounds for i in 1:n
        μ += A[i, i]
    end
    μ /= n
    isfinite(μ) || throw(DomainError(μ, "use a matrix with finite entries or a shorter step"))
    ρ = zero(T)
    @inbounds for j in 1:n
        col = zero(T)
        for i in 1:n
            col += abs(i == j ? A[i, j] - μ : A[i, j])
        end
        ρ = max(ρ, col)
    end
    isfinite(ρ) || throw(DomainError(ρ, "use a matrix with finite one-norm or a shorter step"))
    s, scale = 0, one(T)
    while ρ > one(T)
        ρ /= 2
        scale /= 2
        s += 1
    end
    degree, term = 0, one(T)
    while term > eps(T) / 8
        degree += 1
        term *= ρ / (degree + 1)
    end
    X, Y = isodd(degree + s) ? (work, E) : (E, work)
    fill!(X, zero(eltype(X)))
    # Some extended-precision mul! specializations evaluate βY even
    # for β = 0. Clear stale or uninitialized NaNs before the first use.
    fill!(Y, zero(eltype(Y)))
    for i in axes(X, 1)
        X[i, i] = one(eltype(X))
    end
    for k in degree:-1:1
        c = scale / k
        mul!(Y, A, X, c, zero(T))
        if !iszero(μ)
            shift = -μ * c
            @inbounds for idx in eachindex(Y, X)
                Y[idx] += shift * X[idx]
            end
        end
        for i in axes(Y, 1)
            Y[i, i] += one(T)
        end
        X, Y = Y, X
    end
    for _ in 1:s
        mul!(Y, X, X)
        X, Y = Y, X
        if !all(isfinite, X) || opnorm(X, 1) < one(T) / 2
            throw(DomainError(ρ, "matrix_exp lost accuracy during repeated squaring; shorten the step or use higher precision"))
        end
    end
    if !iszero(μ)
        eμ = exp(μ)
        isfinite(eμ) || throw(DomainError(μ, "matrix_exp overflowed in the scalar trace factor; shorten the step"))
        E .*= eμ
        all(isfinite, E) || throw(DomainError(μ, "matrix_exp overflowed after scaling by exp(tr(A)/n); shorten the step"))
    end
    return E
end

"""
    cayley_map(A::AbstractMatrix)

Return the Cayley transform `(I − A/2)⁻¹(I + A/2)` of a square increment
using a linear solve. The factor of two follows [Iserles et al. (2000)](@cite:Iserles2000),
equation (6.3). The map preserves orthogonality for a skew generator and
symplecticity for a Hamiltonian generator, up to roundoff. A singular
denominator raises `SingularException`. Reduce the step in that case.

```jldoctest
julia> using WaveTimeSteppers

julia> cayley_map([0.0 -2; 2 0]) ≈ [0 -1; 1 0]
true
```
"""
function cayley_map(A::AbstractMatrix)
    lie_dimension(A)
    X = Matrix{float(eltype(A))}(A)
    return lie_cayley!(similar(X), X, similar(X))
end

function lie_cayley!(G, A, D)
    all(isfinite, A) || throw(ArgumentError("supply a finite Cayley increment or reduce the step"))
    for j in axes(A, 2), i in axes(A, 1)
        δ = i == j ? one(eltype(A)) : zero(eltype(A))
        D[i, j] = δ - A[i, j] / 2
        G[i, j] = δ + A[i, j] / 2
    end
    return lie_solve!(D, G)
end

# Eliminate directly on the small dense right hand sides, so no pivot
# vector has to be allocated per stage. See Björck (2015), pp. 39, 44–45.
function lie_solve!(D, G)
    n = size(D, 1)
    for k in 1:n
        p = k
        for i in k+1:n
            abs(D[i, k]) > abs(D[p, k]) && (p = i)
        end
        iszero(D[p, k]) && throw(SingularException(k))
        if p != k
            for j in k:n
                D[k, j], D[p, j] = D[p, j], D[k, j]
            end
            for j in axes(G, 2)
                G[k, j], G[p, j] = G[p, j], G[k, j]
            end
        end
        for i in k+1:n
            m = D[i, k] / D[k, k]
            for j in k+1:n
                D[i, j] -= m * D[k, j]
            end
            for j in axes(G, 2)
                G[i, j] -= m * G[k, j]
            end
        end
    end
    return ldiv!(UpperTriangular(D), G)
end

"""
    commutator(A, B)

Return the matrix Lie bracket `AB − BA` of equally sized square matrices.
The order of the arguments follows [Hairer et al. (2006)](@cite:Hairer2002),
Section IV.7.

```jldoctest
julia> using WaveTimeSteppers

julia> commutator([0 1; 0 0], [0 0; 1 0]) == [1 0; 0 -1]
true
```
"""
function commutator(A::AbstractMatrix, B::AbstractMatrix)
    lie_pair(A, B)
    return commutator!(Matrix{promote_type(eltype(A), eltype(B))}(undef, size(A)), A, B)
end

"""
    commutator!(C, A, B)

Write `AB − BA` into `C` and return it. All three matrices must be square
and of the same size. Separate storage avoids a temporary matrix.
The sign convention is that of [Hairer et al. (2006)](@cite:Hairer2002),
equation (7.3).

```jldoctest
julia> using WaveTimeSteppers

julia> A = [1.0 0; 0 -1];

julia> commutator!(similar(A), A, [0.0 1; 0 0]) == [0 2; 0 0]
true
```
"""
function commutator!(C::AbstractMatrix, A::AbstractMatrix, B::AbstractMatrix)
    lie_pair(A, B)
    lie_pair(A, C)
    if Base.mightalias(C, A) || Base.mightalias(C, B)
        return copyto!(C, commutator(A, B))
    end
    mul!(C, A, B)
    return mul!(C, B, A, -one(eltype(C)), one(eltype(C)))
end

"""
    dexpinv(Ω, V, order::Integer = 4)

Apply the truncated inverse right-trivialized differential of the exponential
to `V`. The sum includes `Bₖ ad(Ω)ᵏ(V)/k!` for `0 ⩽ k < order`, with
`ad(Ω)(V) = [Ω,V]` and `B₁ = −1/2`. The local series and the change
`Ω ↦ −Ω` for a right action are given by [Iserles et al. (2000)](@cite:Iserles2000),
equations (2.46) and (2.47). Use equally sized square matrices and a
positive order. The truncation is intended for small increments.

```jldoctest
julia> using WaveTimeSteppers

julia> dexpinv([1.0 0; 0 0], [0.0 1; 0 0])[1, 2] ≈ 7/12
true
```
"""
function dexpinv(Ω::AbstractMatrix, V::AbstractMatrix, order::Integer = 4)
    lie_pair(Ω, V)
    order >= 1 || throw(ArgumentError("choose a positive truncation order, for example 4"))
    S = float(promote_type(eltype(Ω), eltype(V)))
    F = Matrix{S}(V)
    order == 1 && return F
    W, Z = similar(F), similar(F)
    if order <= 4
        return lie_pullback!(F, Ω, V, W, Z, :exp, order, false)
    end
    # Invert (exp(x) − 1)/x as a formal series over the rationals.
    coefficients = Rational{BigInt}[1]
    copyto!(W, V)
    for k in 1:order-1
        c, d = zero(first(coefficients)), one(BigInt)
        for j in 1:k
            d *= j + 1
            c -= coefficients[k-j+1] / d
        end
        push!(coefficients, c)
        commutator!(Z, Ω, W)
        iszero(c) || (F .+= real(S)(c) .* Z)
        W, Z = Z, W
    end
    return F
end

"""
    dcayinv(Ω, V)

Return the inverse right-trivialized Cayley differential on two square
matrices of equal size. The exact polynomial is `V − [Ω,V]/2 − ΩVΩ/4`
for the normalization of [Iserles et al. (2000)](@cite:Iserles2000),
equation (6.4). It applies where the Cayley chart is regular.

```jldoctest
julia> using WaveTimeSteppers

julia> Ω = [0.0 -1; 1 0];

julia> dcayinv(Ω, Ω) == 1.25Ω
true
```
"""
function dcayinv(Ω::AbstractMatrix, V::AbstractMatrix)
    lie_pair(Ω, V)
    F = Matrix{float(promote_type(eltype(Ω), eltype(V)))}(undef, size(V))
    return lie_pullback!(F, Ω, V, similar(F), similar(F), :cayley, 0, false)
end

# The odd term changes sign for Y′ = Y A. The cubic Bernoulli number vanishes.
function lie_pullback!(F, Ω, V, W, Z, retract, order, right)
    half = (right ? 1 : -1) * one(real(eltype(F))) / 2
    if retract === :cayley
        mul!(W, Ω, V)
        mul!(Z, V, Ω)
        @. F = V + half * (W - Z)
        mul!(F, W, Ω, -one(half) / 4, one(half))
    else
        commutator!(W, Ω, V)
        @. F = V + half * W
        if order >= 3
            commutator!(Z, Ω, W)
            @. F += Z / 12
        end
    end
    return F
end

"""
    hat_so3(ω)

Form the skew matrix representing the map `v ↦ ω × v` in a right-handed
basis. Supply three components of angular velocity, in radians per unit
time, or of a rotation vector, in radians. The sign convention follows
[Iserles et al. (2000)](@cite:Iserles2000), equation (B.1).

```jldoctest
julia> using WaveTimeSteppers

julia> hat_so3([0, 0, 1]) * [1, 0, 0] == [0, 1, 0]
true
```
"""
function hat_so3(ω)
    length(ω) == 3 || throw(DimensionMismatch("supply the three components of the rotation vector"))
    x, y, z = ω
    return [zero(x) -z y; z zero(y) -x; -y x zero(z)]
end

"""
    vee_so3(Ω)

Recover the three components of a rotation vector from a `3 × 3` skew
matrix, inverting the hat map of [Iserles et al. (2000)](@cite:Iserles2000),
equation (B.1). This reads the signed entries directly and assumes skew
symmetry.

```jldoctest
julia> using WaveTimeSteppers

julia> vee_so3(hat_so3((1, 2, 3))) == [1, 2, 3]
true
```
"""
function vee_so3(Ω::AbstractMatrix)
    size(Ω) == (3, 3) || throw(DimensionMismatch("supply a 3 × 3 skew matrix"))
    return [Ω[3, 2], Ω[1, 3], Ω[2, 1]]
end
