# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export StiefelProblem, StiefelMidpoint, StiefelRKMK4, StiefelCayley
export orthogonality_error, symplectic_frame_error

"""
    StiefelProblem(vector_field!; symplectic = false, model = nothing,
                   mode = :qr, track_R = false)

Follow a real frame `Q` with `n` rows, `k ⩽ n` orthonormal columns and
rates in inverse time or inverse length. The callback fills its entire
first argument and leaves `Q` unchanged. The default method is
[`StiefelRKMK4`](@ref). Supply a fixed step and identify parameters
with `model` if a run will be resumed.

In continuous QR mode, `vector_field!(A, Q, t)` supplies the `n × n`
matrix in `Y′ = A Y`. Writing `Y = Q R` gives `Q′ = A Q − Q B` and
`R′ = B R`. The diagonal of `B` equals that of `H = Qᵀ A Q`, its strict
upper triangle equals that of `H + Hᵀ` and its lower triangle vanishes.
This is the triangular choice of [Bridges and Reich (2001)](@cite:Bridges2001c),
equations (1.3) and (4.4). With `track_R = true` supply the pair
`(Q, log_diag_R)`, where the vector contains the logarithms of the
positive diagonal of `R`. Start it at zero for `R = I`. Integrating
`diag(B)` avoids forming exponentially large amplitudes. A finite-time
growth rate need not have reached its limiting Lyapunov exponent.

With `mode = :tangent` write the `n × k` tangent velocity `Q′` directly,
as in [Hairer et al. (2006)](@cite:Hairer2002), Section IV.9.1. With
`mode = :skew` write an `n × n` skew matrix `S` defining `Q′ = S Q`.
These two modes evolve only `Q`.

For `symplectic = true` use a `2k × k` Lagrangian frame, `Qᵀ J Q = 0`,
with `J = [0 I; −I 0]`. Supply a Hamiltonian matrix in QR or skew mode,
or a velocity tangent to both constraints. The Lagrangian subspaces
of [Chardard et al. (2011)](@cite:Chardard2011a), equations (2.2)–(2.5),
are propagated here by a continuous lift. In the orthonormal basis
`[Q JQ]`, requiring `S Q = Q′` and `S JQ = JQ′` determines the lift
uniquely. It preserves the symplectic pairings used by
[Chardard and Bridges (2015)](@cite:Chardard2015), equation (12.9).

```jldoctest
julia> using WaveTimeSteppers

julia> p = StiefelProblem((A, Q, t) -> (A .= [2 0; 0 -1]); track_R = true);

julia> Q, growth = reshape([1.0, 0.0], 2, 1), zeros(1);

julia> evolve!((Q, growth), p, 2; step = 0.25);

julia> orthogonality_error(Q) == 0 && growth ≈ [4]
true
```
"""
struct StiefelProblem{F,M} <: AbstractLieProblem
    vector_field!::F
    symplectic::Bool
    model::M
    mode::Symbol
    track_R::Bool
end
function StiefelProblem(vector_field!; symplectic::Bool = false, model = nothing,
                        mode = :qr, track_R::Bool = false)
    vector_field! === nothing && throw(ArgumentError("supply a vector_field!(A, Q, t) that fills A"))
    mode in (:qr, :tangent, :skew) || throw(ArgumentError("choose mode = :qr, :tangent or :skew"))
    track_R && mode !== :qr && throw(ArgumentError("use mode = :qr to track logarithmic growth"))
    return StiefelProblem(vector_field!, symplectic, model, mode, track_R)
end
adapt_problem(p::StiefelProblem, u) =
    StiefelProblem(LieField(p.vector_field!, 0), p.symplectic, p.model, p.mode, p.track_R)
problem_evaluations(p::StiefelProblem) = lie_count(p.vector_field!)
Base.show(io::IO, p::StiefelProblem) =
    print(io, "StiefelProblem with ", p.mode, " field", p.symplectic ? " on a Lagrangian frame" : "",
          p.track_R ? " and logarithmic growth" : "")

"""
    StiefelMidpoint()

Advance a [`StiefelProblem`](@ref) by the symmetric implicit midpoint
rule. The skew lift of [Bridges and Reich (2001)](@cite:Bridges2001c),
Section 4, is evaluated at the arithmetic mean of both endpoints, using
the implicit midpoint tableau of [Hairer et al. (2006)](@cite:Hairer2002),
page 30. Each iteration solves the resulting Cayley equation. The mean
can lie slightly off the manifold, so the field must extend there.
The method is second order and time reversible up to solver and rounding
errors. Reduce the fixed step if the iteration fails to converge.

```jldoctest
julia> using WaveTimeSteppers

julia> p = StiefelProblem((S, Q, t) -> (S .= [0 -1; 1 0]); mode = :skew);

julia> Q = [1.0 0; 0 1];

julia> step!(Q, TimeStepper(p, Q; method = StiefelMidpoint()), 2) ≈ [0 -1; 1 0]
true
```
"""
struct StiefelMidpoint <: LieGroupMethod end

"""
    StiefelRKMK4(; retract = :exp)

Advance a [`StiefelProblem`](@ref) by the fourth-order construction of
[Iserles et al. (2000)](@cite:Iserles2000), equation (3.4), applied to
a skew lift of the frame velocity. Each stage stays on the manifold up
to rounding errors. Set `retract = :cayley` to replace exponentials by
linear solves with the corresponding exact inverse differential.
Growth rates, when requested, use the same four stages.

```jldoctest
julia> using WaveTimeSteppers

julia> p = StiefelProblem((A, Q, t) -> (A .= [1 1; 0 -1]); symplectic = true);

julia> Q = reshape([1.0, 0.0], 2, 1);

julia> evolve!(Q, p, 1; method = StiefelRKMK4(), step = 0.1);

julia> symplectic_frame_error(Q) < 1e-14
true
```
"""
struct StiefelRKMK4 <: LieGroupMethod
    retract::Symbol
    StiefelRKMK4(; retract = :exp) = new(lie_chart(retract))
end
Base.show(io::IO, m::StiefelRKMK4) = print(io, "StiefelRKMK4(retract = :", m.retract, ")")

"""
    StiefelCayley(order::Integer = 2)

Use the Cayley coordinates of [Iserles et al. (2000)](@cite:Iserles2000),
Section 6.1, for an orthonormal or Lagrangian frame. Choose order two
for explicit midpoint stages or four for classical Runge–Kutta stages.
Each action uses a linear solve. The second-order method is explicit
in its stage values, so use [`StiefelMidpoint`](@ref) when a symmetric
step is needed.

```jldoctest
julia> using WaveTimeSteppers

julia> method_order(StiefelCayley()), method_order(StiefelCayley(4))
(2, 4)
```
"""
struct StiefelCayley <: LieGroupMethod
    order::Int
    function StiefelCayley(order::Integer = 2)
        order in (2, 4) || throw(ArgumentError("choose StiefelCayley(2) or StiefelCayley(4)"))
        return new(order)
    end
end
const FrameMethod = Union{StiefelMidpoint,StiefelRKMK4,StiefelCayley}
default_method(::StiefelProblem) = StiefelRKMK4()
method_order(::StiefelMidpoint) = 2
is_time_symmetric(::StiefelMidpoint) = true
method_order(::StiefelRKMK4) = 4
method_order(m::StiefelCayley) = m.order

# One-sided Jacobi rotations for precisions without a LAPACK SVD.
# Scaling before forming inner products also protects tiny frame defects.
# See Björck (2015), equations (3.6.12) and (3.6.16).
function frame_norm(A::AbstractMatrix{T}) where {T}
    T <: Union{Float32,Float64,ComplexF32,ComplexF64} && return opnorm(A)
    T <: Complex && return frame_norm([real(A) -imag(A); imag(A) real(A)])
    scale = maximum(abs, A; init = zero(T))
    iszero(scale) && return float(scale)
    X = A ./ scale
    n = size(X, 2)
    tol = 4 * eps(eltype(X)) * size(X, 1)
    for _ in 1:max(30, 2n)
        rotated = false
        for j in 2:n, i in 1:j-1
            x, y = view(X, :, i), view(X, :, j)
            a, b, d = dot(x, x), dot(y, y), dot(x, y)
            abs(d) <= tol * sqrt(a) * sqrt(b) && continue
            τ = (b - a) / (2d)
            t = copysign(one(τ), τ) / (abs(τ) + hypot(one(τ), τ))
            c = inv(sqrt(1 + t*t))
            s = t * c
            for l in eachindex(x, y)
                x[l], y[l] = c*x[l] - s*y[l], s*x[l] + c*y[l]
            end
            rotated = true
        end
        rotated || return scale * maximum(norm, eachcol(X))
    end
    throw(ErrorException("the frame norm did not converge, check the data or raise the precision"))
end

"""
    orthogonality_error(Q)

Return the spectral norm of `Q′Q − I` for a frame stored by columns.
A value near machine precision indicates orthonormal columns, the
constraint of [Hairer et al. (2006)](@cite:Hairer2002), equation IV.(9.1).
For real extended precision the norm uses the Jacobi rotations in
[Björck (2015)](@cite:Bjorck2015), Section 3.6.3.

```jldoctest
julia> using WaveTimeSteppers

julia> orthogonality_error([1.0 0; 0 2; 0 0])
3.0
```
"""
orthogonality_error(Q::AbstractMatrix) = frame_norm(Q' * Q - I)

"""
    symplectic_frame_error(Q)

Return the larger of the spectral norms of `QᵀQ − I` and `QᵀJQ` for
a real frame with an even number of rows. The first and second halves
of the rows are paired by `J = [0 I; −I 0]`. The second test measures
the isotropy defect used by [Chardard et al. (2011)](@cite:Chardard2011a),
Section 9. For a real skew matrix its spectral radius equals its
spectral norm.

```jldoctest
julia> using WaveTimeSteppers

julia> symplectic_frame_error([1.0 0; 0 1; 0 0; 0 0])
0.0
```
"""
function symplectic_frame_error(Q::AbstractMatrix{<:Real})
    n = size(Q, 1)
    iseven(n) || throw(DimensionMismatch("supply an even number of rows in canonical pairs"))
    U, V = view(Q, 1:n÷2, :), view(Q, n÷2+1:n, :)
    return max(orthogonality_error(Q), frame_norm(U' * V - V' * U))
end

frame_matrix(p, u) = p.track_R ? first(u) : u

function make_kernel(m::FrameMethod, p::StiefelProblem, u)
    if p.track_R
        u isa Union{Tuple,NamedTuple} && length(u) == 2 && u[2] isa AbstractVector ||
            throw(ArgumentError("for track_R = true supply (Q, log_diag_R) with one vector of logarithms"))
    end
    Q = frame_matrix(p, u)
    Q isa AbstractMatrix{<:Real} || throw(ArgumentError("supply a real matrix Q with orthonormal columns"))
    Base.require_one_based_indexing(Q)
    n, r = size(Q)
    T = eltype(Q)
    r <= n || throw(DimensionMismatch("a frame needs at least as many rows as columns"))
    !p.symplectic || n == 2r || throw(DimensionMismatch("a Lagrangian frame needs twice as many rows as columns"))
    if p.track_R
        Base.require_one_based_indexing(u[2])
        length(u[2]) == r || throw(DimensionMismatch("supply $r logarithms, one for each column"))
        eltype(u[2]) === T || throw(ArgumentError("use the same real precision for Q and log_diag_R"))
    end
    rule = m isa StiefelMidpoint ? nothing : lie_table(T, method_order(m) == 2 ? RKMK2() : RKMK4())
    count = isnothing(rule) ? 1 : length(rule.c)
    chart = m isa StiefelRKMK4 ? m.retract : :cayley
    frame = (velocity = Matrix{T}(undef, n, r), B = Matrix{T}(undef, r, r),
             middle = similar(Q), logs = Matrix{T}(undef, r, count))
    return lie_stages(m, chart, rule, frame, Q, n, count)
end

function probe_problem!(u, s::TimeStepper, k::LieStages{<:FrameMethod})
    finite_state(u) || throw(ArgumentError("start from a finite frame and finite growth data"))
    p = s.problem
    Q = frame_matrix(p, u)
    defect = p.symplectic ? symplectic_frame_error(Q) : orthogonality_error(Q)
    defect <= 128 * size(Q, 1) * eps(eltype(Q)) || throw(ArgumentError(
        p.symplectic ? "start with QᵀQ = I and QᵀJQ = 0 in the working precision" :
                       "start with orthonormal columns in the working precision"))
    return nothing
end

# Multiplication by J exchanges the two row blocks and negates the second.
paired_row(i, r) = i <= r ? i + r : i - r
paired_sign(i, r) = i <= r ? 1 : -1

function check_frame_field(A, p, r)
    tol = 128 * size(A, 1) * eps(eltype(A)) * maximum(abs, A)
    for j in axes(A, 2), i in 1:j
        if p.mode === :skew
            abs(A[i, j] + A[j, i]) <= tol ||
                throw(ArgumentError("use a skew generator or choose mode = :qr"))
        end
        if p.symplectic
            a = paired_sign(i, r) * A[paired_row(i, r), j]
            b = paired_sign(j, r) * A[paired_row(j, r), i]
            abs(a - b) <= tol || throw(ArgumentError(
                "supply a Hamiltonian generator with J A symmetric or choose symplectic = false"))
        end
    end
end

function check_frame_tangent(Q, F, H, symplectic)
    n, r = size(Q)
    tol = 128 * n * eps(eltype(Q)) * maximum(abs, F)
    for j in 1:r, i in 1:j
        abs(H[i, j] + H[j, i]) <= tol ||
            throw(ArgumentError("supply a tangent velocity F with QᵀF skew or use mode = :qr"))
        if symplectic
            a = zero(eltype(Q))
            for l in 1:r
                a += Q[l, i]*F[l+r, j] - Q[l+r, i]*F[l, j] - Q[l, j]*F[l+r, i] + Q[l+r, j]*F[l, i]
            end
            abs(a) <= tol || throw(ArgumentError("supply a Lagrangian tangent velocity with QᵀJF symmetric"))
        end
    end
end

# The skew lift is not unique for a thin frame. Set its block on the
# orthogonal complement to zero. On the frame, write V = Q′, K = QᵀV.
# Then S = (V − QK/2)Qᵀ − Q(V − QK/2)ᵀ is skew and SQ = V.
# For a Lagrangian frame, instead extend SQ = V by S(JQ) = JV.
# Skew symmetrization gives a strongly skew extension even off the manifold.
function frame_lift!(A, Q, V, K, Z, symplectic)
    n, r = size(Q)
    if symplectic
        mul!(Z, V, transpose(Q))
        for j in 1:n, i in 1:n
            a, b = paired_row(i, r), paired_row(j, r)
            σ = paired_sign(i, r) * paired_sign(j, r)
            A[i, j] = ((Z[i, j] - Z[j, i]) + σ * (Z[a, b] - Z[b, a])) / 2
        end
    else
        mul!(K, transpose(Q), V)
        mul!(V, Q, K, -one(eltype(Q)) / 2, one(eltype(Q)))
        mul!(Z, V, transpose(Q))
        A .= Z .- transpose(Z)
    end
    return A
end

function lie_rate!(k, p::StiefelProblem, Q, t, j, on_frame = true)
    V, B, A = k.frame.velocity, k.frame.B, k.A
    r = size(Q, 2)
    copyto!(k.stage, Q)
    p.vector_field!(p.mode === :tangent ? V : A, k.stage, t)
    k.stage == Q || throw(ArgumentError("vector_field! changed Q, write only into its first argument"))
    if p.mode === :tangent
        if on_frame
            mul!(B, transpose(Q), V)
            check_frame_tangent(Q, V, B, p.symplectic)
        end
    else
        (p.mode === :skew || p.symplectic) && check_frame_field(A, p, r)
        p.mode === :skew && return A
        mul!(V, A, Q)
        mul!(B, transpose(Q), V)
        for b in 1:r
            p.track_R && (k.frame.logs[b, j] = B[b, b])
            for a in 1:b-1
                B[a, b] += B[b, a]
                B[b, a] = zero(eltype(B))
            end
        end
        mul!(V, Q, B, -one(eltype(Q)), one(eltype(Q)))
    end
    return frame_lift!(A, Q, V, B, k.Z, p.symplectic)
end

function trial!(out, estimate, k::LieStages{<:Union{StiefelRKMK4,StiefelCayley}},
                p::StiefelProblem, u, t, h, keep)
    lie_rk!(frame_matrix(p, out), k, p, frame_matrix(p, u), :left, t, h)
    if p.track_R
        copyto!(out[2], u[2])
        mul!(out[2], k.frame.logs, k.rule.b, h, one(h))
    end
    return out
end

# Solve Q₁ = cay(h S((Q₀ + Q₁)/2, t + h/2)) Q₀ by fixed-point iteration.
# Always form the endpoint by a group action, even on the final iteration.
function trial!(out, estimate, k::LieStages{StiefelMidpoint}, p::StiefelProblem, u, t, h, keep)
    Q, X = frame_matrix(p, u), frame_matrix(p, out)
    M = copyto!(k.frame.middle, Q)
    tm = t.first + h / 2
    tol = 4 * eps(typeof(h))
    for iteration in 1:max(64, 2 * precision(typeof(h)))
        lie_rate!(k, p, M, tm, 1, iteration == 1)
        k.Ω .= h .* k.A
        lie_apply!(X, k, :left, Q)
        residual = zero(h)
        for i in eachindex(M, Q, X)
            mid = (Q[i] + X[i]) / 2
            residual = max(residual, abs(mid - M[i]))
            M[i] = mid
        end
        if residual <= tol
            if p.track_R
                for i in eachindex(out[2])
                    out[2][i] = u[2][i] + h * k.frame.logs[i, 1]
                end
            end
            return out
        end
    end
    throw(DomainError(h, "the implicit frame midpoint did not converge, reduce the step"))
end
