# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Generic-precision Gaussian quadrature rules, Laguerre zeros, and spectral
# integration matrices built in pure Julia (LinearAlgebra only), supporting
# Float32, Float64, Double64, and arbitrary-precision BigFloat.

# Evaluate Legendre polynomial P_n(x) and its derivative P_n'(x) on [-1, 1].
function legendre_pd(n::Int, x::T) where {T<:AbstractFloat}
    n == 0 && return one(T), zero(T)
    n == 1 && return x, one(T)
    p0, p1 = one(T), x
    for k in 2:n
        p2 = ((2k - 1) * x * p1 - (k - 1) * p0) / k
        p0, p1 = p1, p2
    end
    dp = n * (x * p1 - p0) / (x * x - one(T))
    return p1, dp
end

# Evaluate generalized Laguerre polynomial L_n^(α)(x) and its derivative d/dx L_n^(α)(x).
function generalized_laguerre_pd(n::Int, α::Real, x::T) where {T<:AbstractFloat}
    a = T(α)
    n == 0 && return one(T), zero(T)
    if n == 1
        return one(T) + a - x, -one(T)
    end
    l0 = one(T)
    l1 = one(T) + a - x
    for k in 2:n
        l2 = ((2k - 1 + a - x) * l1 - (k - 1 + a) * l0) / k
        l0, l1 = l1, l2
    end
    # d/dx L_n^(α)(x) = -L_{n-1}^(α+1)(x) = (n L_n^(α)(x) - (n + α) L_{n-1}^(α)(x)) / x
    dl = iszero(x) ? -binomial_laguerre_slope(n, a) : (n * l1 - (n + a) * l0) / x
    return l1, dl
end

function binomial_laguerre_slope(n::Int, a::T) where {T<:AbstractFloat}
    # Value of L_{n-1}^(a+1)(0) = Γ(n + a + 1) / (Γ(n) Γ(a + 2)) computed multiplicatively
    val = one(T)
    for k in 1:(n - 1)
        val = val * (k + a + one(T)) / k
    end
    return val
end

"""
    generalized_laguerre(n, α, x)

Evaluate the generalized Laguerre polynomial `Lₙ^(α)(x)` in the precision of `x`.
"""
generalized_laguerre(n::Int, α::Real, x::AbstractFloat) = first(generalized_laguerre_pd(n, α, x))

# Generic-precision Newton polish of a root of f(x) = 0 given f_and_df(x) -> (f, df).
function newton_polish(f_and_df, x0::T) where {T<:AbstractFloat}
    x = x0
    tol = 4 * eps(T)
    for _ in 1:64
        fx, dfx = f_and_df(x)
        iszero(fx) && break
        dx = fx / dfx
        x -= dx
        abs(dx) <= tol * max(one(T), abs(x)) && break
    end
    return x
end

# Float64 Golub–Welsch eigenvalues for initial guesses (always symmetric tridiagonal).
function gw_initial_roots(diag_f64::Vector{Float64}, off_f64::Vector{Float64})
    length(diag_f64) == 1 && return copy(diag_f64)
    return sort(eigen(SymTridiagonal(diag_f64, off_f64)).values)
end

"""
    gauss_legendre(::Type{T}, n::Integer) -> (nodes, weights)

Compute the `n`-point Gauss–Legendre quadrature nodes and weights on `[0, 1]`
in floating-point precision `T`.
"""
function gauss_legendre(::Type{T}, n::Integer) where {T<:AbstractFloat}
    m = Int(n)
    m >= 1 || throw(ArgumentError("gauss_legendre requires n >= 1 (got $n)"))
    W = promote_type(T, Float64)
    if m == 1
        return T[one(T) / 2], T[one(T)]
    end
    off = [k / sqrt(4.0 * k * k - 1.0) for k in 1:(m - 1)]
    r64 = gw_initial_roots(zeros(Float64, m), off)
    nodes = Vector{T}(undef, m)
    weights = Vector{T}(undef, m)
    half = W(1) / 2
    for i in 1:((m + 1) ÷ 2)
        ξ = newton_polish(x -> legendre_pd(m, x), W(r64[i]))
        _, dp = legendre_pd(m, ξ)
        w = W(1) / ((one(W) - ξ * ξ) * dp * dp)       # weight on [0, 1] is 1/2 of [-1, 1] weight 2/((1-ξ²)P'²)
        j = m + 1 - i
        nodes[i] = T((ξ + one(W)) * half)
        nodes[j] = T((one(W) - ξ) * half)
        weights[i] = T(w)
        weights[j] = T(w)
    end
    if isodd(m)
        mid = (m + 1) ÷ 2
        nodes[mid] = T(half)
    end
    return nodes, weights
end

"""
    gauss_lobatto(::Type{T}, n::Integer) -> (nodes, weights)

Compute the `n`-point Gauss–Lobatto quadrature nodes and weights on `[0, 1]`
(`n ⩾ 2`, including both endpoints `0` and `1`) in precision `T`.
"""
function gauss_lobatto(::Type{T}, n::Integer) where {T<:AbstractFloat}
    m = Int(n)
    m >= 2 || throw(ArgumentError("gauss_lobatto requires n >= 2 (got $n)"))
    W = promote_type(T, Float64)
    nodes = Vector{T}(undef, m)
    weights = Vector{T}(undef, m)
    nodes[1], nodes[m] = zero(T), one(T)
    w_end = W(1) / (W(m) * W(m - 1))
    weights[1], weights[m] = T(w_end), T(w_end)
    m == 2 && return nodes, weights
    # Interior nodes are zeros of P'_{m-1}(ξ) = 0 on (-1, 1).
    # For P_k(ξ), (1 - ξ²) P_k'' - 2 ξ P_k' + k(k+1) P_k = 0 => P_k'' = (2ξ P_k' - k(k+1) P_k)/(1 - ξ²).
    k = m - 1
    half = W(1) / 2
    for i in 2:((m + 1) ÷ 2)
        guess = -cos(pi * (i - 1) / k)
        ξ = newton_polish(W(guess)) do x
            p, dp = legendre_pd(k, x)
            ddp = (2 * x * dp - k * (k + 1) * p) / (one(W) - x * x)
            return dp, ddp
        end
        p, _ = legendre_pd(k, ξ)
        w = W(1) / (W(m) * W(m - 1) * p * p)
        j = m + 1 - i
        nodes[i] = T((ξ + one(W)) * half)
        nodes[j] = T((one(W) - ξ) * half)
        weights[i] = T(w)
        weights[j] = T(w)
    end
    if isodd(m)
        mid = (m + 1) ÷ 2
        nodes[mid] = T(half)
    end
    return nodes, weights
end

"""
    gauss_radau_right(::Type{T}, n::Integer) -> (nodes, weights)

Compute the `n`-point right-endpoint Gauss–Radau quadrature nodes and weights on `(0, 1]`
(including `1`, excluding `0`) in precision `T`.
"""
function gauss_radau_right(::Type{T}, n::Integer) where {T<:AbstractFloat}
    m = Int(n)
    m >= 1 || throw(ArgumentError("gauss_radau_right requires n >= 1 (got $n)"))
    W = promote_type(T, Float64)
    if m == 1
        return T[one(T)], T[one(T)]
    end
    # Right-Radau nodes on [-1, 1] are ξ = 1 and the m-1 zeros of P_{m-1}(ξ) - P_m(ξ) = 0,
    # equivalently Jacobi P_{m-1}^{(1,0)}(ξ) = 0. Golub-Welsch for (α=1, β=0) gives initial guesses.
    # For Jacobi (α=1, β=0), monic recurrence:
    # a_k = (β² - α²) / ((2k+α+β)(2k+α+β+2)) = -1 / ((2k+1)(2k+3)) for k = 0..m-2
    # b_k = sqrt(4 k (k+1) k (k+1) / ((2k+1)² (2k) (2k+2))) = k(k+1) / ((2k+1) sqrt(k(k+1))) ...
    # Exact symmetric tridiagonal entries for Jacobi(α=1, β=0), size r = m - 1:
    r = m - 1
    diag_f = [-1.0 / ((2k + 1) * (2k + 3)) for k in 0:(r - 1)]
    off_f = [sqrt(k * (k + 1.0)) / (2k + 1) for k in 1:(r - 1)]
    r64 = gw_initial_roots(diag_f, off_f)
    nodes = Vector{T}(undef, m)
    weights = Vector{T}(undef, m)
    half = W(1) / 2
    for i in 1:r
        ξ = newton_polish(W(r64[i])) do x
            pm1, dpm1 = legendre_pd(m - 1, x)
            pm, dpm = legendre_pd(m, x)
            return pm1 - pm, dpm1 - dpm
        end
        pm1, _ = legendre_pd(m - 1, ξ)
        # Weight on [-1, 1] for right Radau (ξ_m = +1): (1 + ξ) / (m² P_{m-1}(ξ)²); on [0, 1] divide by 2.
        w = (one(W) + ξ) / (2 * W(m) * W(m) * pm1 * pm1)
        nodes[i] = T((ξ + one(W)) * half)
        weights[i] = T(w)
    end
    nodes[m] = one(T)
    weights[m] = T(W(1) / (W(m) * W(m)))
    return nodes, weights
end

"""
    laguerre_zeros(::Type{T}, n::Integer) -> Vector{T}

Compute the `n` positive real zeros of the standard Laguerre polynomial `Lₙ(x) = 0`
in ascending order in precision `T`.
"""
function laguerre_zeros(::Type{T}, n::Integer) where {T<:AbstractFloat}
    m = Int(n)
    m >= 1 || throw(ArgumentError("laguerre_zeros requires n >= 1 (got $n)"))
    W = promote_type(T, Float64)
    if m == 1
        return T[one(T)]
    end
    diag_f = Float64[2k - 1 for k in 1:m]
    off_f = Float64[k for k in 1:(m - 1)]
    r64 = gw_initial_roots(diag_f, off_f)
    roots = Vector{T}(undef, m)
    for i in 1:m
        x = newton_polish(z -> generalized_laguerre_pd(m, 0, z), W(r64[i]))
        roots[i] = T(x)
    end
    return roots
end

"""
    gauss_laguerre(::Type{T}, n::Integer) -> (nodes, weights)

Compute the `n`-point Gauss–Laguerre quadrature nodes and weights for
`∫₀^∞ e^(−x) f(x) dx ≈ ∑ wⱼ f(xⱼ)` in precision `T`.
"""
function gauss_laguerre(::Type{T}, n::Integer) where {T<:AbstractFloat}
    m = Int(n)
    W = promote_type(T, Float64)
    roots = laguerre_zeros(W, m)
    weights = Vector{T}(undef, m)
    nodes = Vector{T}(undef, m)
    for i in 1:m
        x = roots[i]
        lp1 = generalized_laguerre(m + 1, 0, x)
        w = x / (W(m + 1)^2 * lp1 * lp1)
        nodes[i] = T(x)
        weights[i] = T(w)
    end
    return nodes, weights
end

# Lagrange basis polynomial ℓ_j(t) for distinct nodes c[1:m].
function lagrange_eval(c::AbstractVector{T}, j::Int, t::T) where {T<:AbstractFloat}
    num = one(T)
    den = one(T)
    cj = c[j]
    @inbounds for k in eachindex(c)
        k == j && continue
        ck = c[k]
        num *= (t - ck)
        den *= (cj - ck)
    end
    return num / den
end

"""
    spectral_integration_matrix(nodes::AbstractVector{T}) -> Matrix{T}

Compute the spectral integration matrix `S` with entries
`S[i, j] = ∫₀^{nodes[i]} ℓⱼ(s) ds`, where `ℓⱼ` is the `j`-th Lagrange basis
polynomial on `nodes`. Evaluated exactly by Gauss–Legendre quadrature in precision `T`.
"""
function spectral_integration_matrix(nodes::AbstractVector{T}) where {T<:AbstractFloat}
    m = length(nodes)
    W = promote_type(T, Float64)
    c = W.(nodes)
    # Degree of ℓ_j is m-1, so ceil(m/2) Gauss-Legendre points integrate ℓ_j exactly.
    q = max(1, (m + 1) ÷ 2)
    gq, gw = gauss_legendre(W, q)
    S = Matrix{T}(undef, m, m)
    for i in 1:m
        ci = c[i]
        for j in 1:m
            acc = zero(W)
            for k in 1:q
                acc += gw[k] * lagrange_eval(c, j, ci * gq[k])
            end
            S[i, j] = T(ci * acc)
        end
    end
    return S
end

"""
    gauss_legendre_tableau(::Type{T}, s::Integer) -> (c, A, b)

Compute the `s`-stage, order-`2s` symplectic Gauss–Legendre Runge–Kutta collocation
tableau `(c, A, b)` in generic precision `T` (Hairer, Lubich, and Wanner 2006,
Section II.1.3 and Theorem VI.4.2).
"""
function gauss_legendre_tableau(::Type{T}, s::Integer) where {T<:AbstractFloat}
    c, b = gauss_legendre(T, s)
    A = spectral_integration_matrix(c)
    return c, A, b
end
