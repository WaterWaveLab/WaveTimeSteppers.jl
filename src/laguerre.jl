# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export LaguerreStep

"""
    LaguerreStep(order::Integer = 4; gamma = nothing, sweeps = 6, tol = nothing)

Advance `u′ = L u + N(u,t)` using the Laguerre time modes of
[Deeb, Dutykh and Parezanović (2026)](@cite:Deeb2026Laguerre).
All modes use one shifted operator `I − γ h L`. For a zero remainder
the step takes exactly `order` solves. See also the linear recurrence
of [Mancuso and Ubertini (2002)](@cite:Mancuso2002), equations (31) and (36).

The default filters for orders one through six give A-stability and
stiff decay for the homogeneous linear test equation. The stiff limit
is `Lₙ(1/γ)`, by [Causley et al. (2016)](@cite:Causley2016), equation (26).
At order three their smallest zero gives `|R(i/5)| ≈ 1.00216`, contrary
to Theorem 6(3). The middle zero gives the stable filter. A positive
custom `gamma` permits any order but carries no stability guarantee.

The nonlinear iteration projects the remainder on the half-line with
weight `exp(−x)`, using twice as many Gauss–Laguerre points as modes.
The callback must be defined at `t + γ h x` even **beyond the step**.
The rule is exact for quadratic and cubic functions of the polynomial
trajectory with constant coefficients. Use at least as many sweeps as
the desired order for a smooth nonlinear problem and a step small enough
for convergence. An optional absolute `tol` stops the iteration when
every mode changes by at most that amount. Use zero sweeps only for a
vanishing remainder. For order two and above, the last weighted mode
estimates the difference from truncating the sum one term earlier.
It does not measure the convergence of the nonlinear iteration.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(-10));

julia> u = [1.0];

julia> evolve!(u, p, 0.1; method = LaguerreStep(4), step = 0.001);

julia> abs(u[1] - exp(-1)) < 1e-8
true
```
"""
struct LaguerreStep{G,A} <: TimeMethod
    order::Int
    gamma::G
    sweeps::Int
    tol::A
    function LaguerreStep(order::Integer = 4; gamma = nothing, sweeps::Integer = 6, tol = nothing)
        !(order isa Bool) && order >= 1 || throw(ArgumentError("use a positive integer number of Laguerre modes"))
        order <= 6 || gamma !== nothing ||
            throw(ArgumentError("supply a positive gamma for more than six Laguerre modes"))
        gamma === nothing || (gamma isa Real && !(gamma isa Bool) && isfinite(gamma) && gamma > 0) ||
            throw(ArgumentError("use a positive finite Laguerre filter gamma"))
        !(sweeps isa Bool) && sweeps >= 0 || throw(ArgumentError("give a nonnegative integer number of Laguerre sweeps"))
        tol === nothing || (tol isa Real && isfinite(tol) && tol >= 0) ||
            throw(ArgumentError("use a finite nonnegative tolerance for the mode changes"))
        new{typeof(gamma),typeof(tol)}(order, gamma, sweeps, tol)
    end
end

function Base.show(io::IO, m::LaguerreStep)
    print(io, "LaguerreStep(", m.order, "; gamma = ", m.gamma, ", sweeps = ", m.sweeps,
          ", tol = ", m.tol, ")")
end
needs_rotation(::LaguerreStep) = false
method_order(m::LaguerreStep) = m.order
has_error_estimate(m::LaguerreStep) = m.order >= 2

struct LaguerreStages{T,S,F}
    gamma::T
    sweeps::Int
    tol::T
    endpoint::Vector{T}
    times::Vector{T}
    basis::Matrix{T}
    projection::Matrix{T}
    modes::Vector{S}
    rates::Vector{S}
    stage::S
    rate::S
    reference::S
    cache::F
end

function make_kernel(m::LaguerreStep, L::LinearPart, u)
    T = real_type(u)
    W = promote_type(T, Float64)
    n = m.order
    # The indices refer to increasing zeros of Lₙ, not increasing γ.
    γ = m.gamma === nothing ? inv(laguerre_zeros(W, n)[(1, 2, 2, 2, 3, 3)[n]]) : W(m.gamma)
    isfinite(T(γ)) && T(γ) > 0 || throw(ArgumentError("choose gamma within the range of $T"))
    x, w = gauss_laguerre(W, 2n)
    mode(k, x) = (-γ)^k * generalized_laguerre(k, -1, x)
    endpoint = T[mode(k, inv(γ)) for k in 1:n]
    basis = T[mode(k, ξ) for k in 1:n, ξ in x]
    # The derivative basis is Pₘ(s) = (−γ)ᵐ Lₘ(s/γ). Orthogonality in
    # x = s/γ gives the coefficient of Pₘ by division by (−γ)ᵐ.
    projection = T[w[j] * generalized_laguerre(k, 0, x[j]) / (-γ)^k
                   for k in 0:n-1, j in eachindex(x)]
    all(isfinite, basis) && all(isfinite, projection) && all(isfinite, endpoint) ||
        throw(ArgumentError("the Laguerre coefficients overflowed, use fewer modes or higher precision"))
    LaguerreStages(T(γ), m.sweeps, T(something(m.tol, 0)), endpoint, T.(γ .* x),
                   basis, projection, [new_state(u) for _ in 1:n], [new_state(u) for _ in 1:n],
                   new_state(u), new_state(u), new_state(u), ShiftedCache(T))
end

method_order(k::LaguerreStages) = length(k.modes)
error_order(k::LaguerreStages) = length(k.modes) == 1 ? 0 : length(k.modes)
probe_problem!(u, s::TimeStepper, ::LaguerreStages) = check_problem!(u, s)
start_rate!(k::LaguerreStages, p, u, t, keep::Bool) = p.nonlinear!(k.rates[1], u, t)
accept!(::LaguerreStages, L, u, v, h, reusable) = nothing
forget!(::LaguerreStages) = nothing

# Since Tₖ = Pₖ + γ Pₖ₋₁ and Tₖ′ = Pₖ₋₁, matching Pₖ₋₁ gives
# Xₖ = h L (Xₖ₋₁ + γ Xₖ) + h bₖ₋₁. Overwrite modes in increasing order.
function laguerre_modes!(k, L, u, h, homogeneous, cache)
    previous = u
    change = zero(h)
    for i in eachindex(k.modes)
        x = k.modes[i]
        apply_linear!(k.rate, L, previous)
        homogeneous || add_state!(k.rate, one(h), k.rates[i])
        each_field(r -> (r .*= h), k.rate)
        homogeneous || copy_state!(k.stage, x)
        solve_shifted!(x, L, k.gamma * h, k.rate; cache)
        if !homogeneous
            add_state!(k.stage, -one(h), x)
            change = max(change, largest(k.stage))
        end
        previous = x
    end
    return change
end

# Subtract a constant before projection so that a constant force has no
# leakage into the higher modes, even in single precision.
function laguerre_project!(k, p, u, t, h)
    foreach(zero_state!, k.rates)
    for j in eachindex(k.times)
        copy_state!(k.stage, u)
        for i in eachindex(k.modes)
            add_state!(k.stage, k.basis[i,j], k.modes[i])
        end
        time = stage_time(t, k.times[j], h)
        isfinite(time) && finite_state(k.stage) || return false
        p.nonlinear!(k.rate, k.stage, time)
        finite_state(k.rate) || return false
        if j == 1
            copy_state!(k.reference, k.rate)
            copy_state!(k.rates[1], k.rate)
        else
            add_state!(k.rate, -one(h), k.reference)
            for i in eachindex(k.rates)
                add_state!(k.rates[i], k.projection[i,j], k.rate)
            end
        end
    end
    return true
end

function trial!(v, est, k::LaguerreStages, p::SemilinearProblem, u, t, h, keep)
    # A homogeneous predictor avoids inferring N ≡ 0 from just N(u,t).
    cache = !keep && p.linear isa MatrixLinear ? ShiftedCache(typeof(h)) : k.cache
    laguerre_modes!(k, p.linear, u, h, true, cache)
    for sweep in 1:max(1, k.sweeps)
        if !laguerre_project!(k, p, u, t, h)
            est === nothing && throw(DomainError(h,
                "nonfinite Laguerre sample, shorten the step and define the force beyond its end"))
            each_field(x -> fill!(x, oftype(h, Inf)), est)
            return copy_state!(v, u)
        end
        sweep == 1 && all(x -> iszero(largest(x)), k.rates) && break
        k.sweeps > 0 || throw(ArgumentError("the remainder is nonzero, use positive Laguerre sweeps"))
        laguerre_modes!(k, p.linear, u, h, false, cache) <= k.tol && break
    end
    copy_state!(v, u)
    for i in eachindex(k.modes)
        add_state!(v, k.endpoint[i], k.modes[i])
    end
    est === nothing || add_state!(zero_state!(est), last(k.endpoint), last(k.modes))
    return v
end
