# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ImplicitMidpoint(; tol = nothing, maxiter = 30, jacobian = nothing, solver = :auto)

Find the midpoint `m` from `m = u + (h/2) (L m + N(m, t + h/2))` and
advance to `2m − u`. This symmetric, second-order, A-stable rule is
symplectic on canonical Hamiltonian systems. It preserves every quadratic
invariant in exact arithmetic with an exact stage solve. In practice,
rounding and the nonlinear residual limit that conservation. See
[Hairer, Lubich and Wanner (2006)](@cite:Hairer2002), Eq. (I.1.7),
Theorems IV.2.1 and VI.3.5.

The `:fixedpoint` iteration solves with `I − (h/2) L` at every iteration.
The `:newton` solver differentiates the remaining nonlinear term `N`.
The default `:auto` switches from fixed point to Newton for slow or
divergent iteration and starts with Newton when given a Jacobian.
The stopping tolerance on the preconditioned residual is relative to
the larger of the initial and midpoint maximum norms. Its default is
`16eps(T)` for real state precision `T`. A failure after `maxiter`
updates raises a `DomainError` before the step is committed.

Supply either `jacobian!(J, m, time)` filling the dense derivative of
`N` alone or `jacobian!(out, v, m, time)` filling its action on `v`.
The latter can wrap `WaterWaveBase.jacobian_action` and uses matrix-free
GMRES following [Saad and Schultz (1986)](@cite:Saad1986), Section 3.
Dense coordinates follow the fields in `components` order and entries
in column-major order, with each complex entry represented by its real
then imaginary part. Without a callback the solver uses finite differences,
switching to matrix-free products above 128 real coordinates. Newton
needs scalar access to the fields. Use `:fixedpoint` to avoid this.
Choose a fixed step small enough to resolve the nonlinear motion.

```jldoctest
using WaveTimeSteppers
p = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(im))
u = ComplexF64[1]
s = TimeStepper(p, u; method = ImplicitMidpoint())
step!(u, s, 2.0)
only(u) ≈ im

# output
true
```
"""
struct ImplicitMidpoint{R,J} <: TimeMethod
    tol::R
    maxiter::Int
    jacobian::J
    solver::Symbol
    function ImplicitMidpoint(; tol = nothing, maxiter = 30, jacobian = nothing, solver = :auto)
        tol === nothing || (tol isa Real && !(tol isa Bool) && isfinite(tol) && tol > 0) ||
            throw(ArgumentError("give a finite positive midpoint tolerance or use tol = nothing"))
        maxiter isa Integer && !(maxiter isa Bool) && 1 <= maxiter <= typemax(Int) ||
            throw(ArgumentError("give a positive integer maxiter for the midpoint solve"))
        solver isa Symbol && solver in (:auto, :fixedpoint, :newton) ||
            throw(ArgumentError("choose midpoint solver = :auto, :fixedpoint or :newton"))
        solver === :fixedpoint && jacobian !== nothing &&
            throw(ArgumentError("a fixed point uses no Jacobian, choose solver = :newton or omit jacobian"))
        return new{typeof(tol),typeof(jacobian)}(tol, Int(maxiter), jacobian, solver)
    end
end
is_time_symmetric(::ImplicitMidpoint) = true

function Base.show(io::IO, m::ImplicitMidpoint)
    print(io, "ImplicitMidpoint(tol = ", repr(m.tol), ", maxiter = ", m.maxiter,
          ", jacobian = ", repr(m.jacobian), ", solver = :", m.solver, ")")
end

method_order(::ImplicitMidpoint) = 2
needs_rotation(::ImplicitMidpoint) = false
has_error_estimate(::ImplicitMidpoint) = false
make_kernel(::ImplicitMidpoint, p::AbstractTimeProblem, u) = throw(ArgumentError(
    "use ImplicitMidpoint with a SemilinearProblem supplying L and the nonlinear rate"))

# A dense solve needs the Jacobian and a right-hand side. In the Krylov
# variant the matrix holds only the small upper Hessenberg factor.
struct MidpointNewton{T,S}
    direction::S
    matrix::Matrix{T}
    b::Vector{T}
    basis::Matrix{T}
    cosine::Vector{T}
    sine::Vector{T}
end

mutable struct MidpointStages{T,S,M,C}
    const method::M
    const tol::T
    const cache::C
    const rates::Tuple{S}
    const linear::S
    const mid::S
    const rhs::S
    const residual::S
    newton::Union{Nothing,MidpointNewton{T,S}}
end

function make_kernel(m::ImplicitMidpoint, p::SemilinearProblem, u)
    T = real_type(u)
    tol = isnothing(m.tol) ? 16eps(T) : T(m.tol)
    isfinite(tol) && tol > 0 || throw(ArgumentError("choose a midpoint tolerance representable in $T"))
    k = MidpointStages(m, tol, ShiftedCache(T), (new_state(u),), new_state(u),
                       new_state(u), new_state(u), new_state(u), nothing)
    # Large wave fields that converge by fixed point need no Krylov basis.
    if m.solver === :newton || m.jacobian !== nothing
        k.newton = midpoint_workspace(k, zero(clock_type(T)))
    end
    return k
end

method_order(::MidpointStages) = 2
error_order(::MidpointStages) = 0
accept!(::MidpointStages, L, u, v, H, unchanged) = nothing
forget!(::MidpointStages) = nothing
probe_problem!(u, s::TimeStepper, ::MidpointStages) = check_problem!(u, s)
start_rate!(k::MidpointStages, p, u, t, keep::Bool) = p.nonlinear!(only(k.rates), u, t)

function midpoint_workspace(k::MidpointStages{T}, time) where {T}
    jac = k.method.jacobian
    n = sum(x -> length(x) * (eltype(x) <: Real ? 1 : 2), components(k.mid))
    action = jac === nothing ? n > 128 : applicable(jac, k.rhs, k.residual, k.mid, time)
    if !action && jac !== nothing && !applicable(jac, Matrix{T}(undef, 0, 0), k.mid, time)
        throw(ArgumentError("provide the derivative of N as jacobian!(J, u, t) or jacobian!(out, v, u, t)"))
    end
    m = action ? min(n, 24) : 0
    A = action ? zeros(T, m+1, m) : zeros(T, n, n)
    return MidpointNewton(new_state(k.mid), A, zeros(T, action ? m+1 : n),
                          zeros(T, n, action ? m+1 : 0), zeros(T, m), zeros(T, m))
end

# Real coordinates also handle a nonlinear function of both u and conj(u).
function midpoint_pack!(v, u)
    j = 0
    for x in components(u), i in eachindex(x)
        v[j += 1] = real(x[i])
        if eltype(x) <: Complex
            v[j += 1] = imag(x[i])
        end
    end
    return v
end

function midpoint_unpack!(u, v)
    j = 0
    for x in components(u), i in eachindex(x)
        a = v[j += 1]
        x[i] = eltype(x) <: Complex ? complex(a, v[j += 1]) : a
    end
    return u
end

# Form a column or a directional product of I − α (I − α L)⁻¹ N′.
# A supplied dense Jacobian has already filled the input column.
function midpoint_product!(column, work, k, p, time, α, direction, scale)
    jac = k.method.jacobian
    if jac === nothing
        δ = sqrt(eps(typeof(α))) * (iszero(scale) ? one(α) : scale)
        copy_state!(work, k.mid)
        add_state!(work, δ, direction)
        p.nonlinear!(k.rhs, work, time)
        each_field((x, f) -> (x .= (x .- f) ./ δ), k.rhs, only(k.rates))
    elseif direction === nothing
        midpoint_unpack!(k.rhs, column)
    else
        jac(k.rhs, direction, k.mid, time)
    end
    solve_shifted!(work, p.linear, α, k.rhs; cache = k.cache)
    midpoint_pack!(column, work)
    column .*= -α
    return column
end

# Partial pivoting, overwriting the right-hand side to avoid a pivot
# allocation at every Newton correction. The lower factor is discarded.
function midpoint_eliminate!(A, b)
    n = length(b)
    for j in 1:n
        pivot = j
        for i in j+1:n
            abs(A[i, j]) > abs(A[pivot, j]) && (pivot = i)
        end
        if pivot != j
            for i in j:n
                A[j, i], A[pivot, i] = A[pivot, i], A[j, i]
            end
            b[j], b[pivot] = b[pivot], b[j]
        end
        iszero(A[j, j]) && return false
        for i in j+1:n
            a = A[i, j] / A[j, j]
            b[i] -= a * b[j]
            for l in j+1:n
                A[i, l] -= a * A[j, l]
            end
        end
    end
    return midpoint_backsolve!(A, b, n)
end

function midpoint_backsolve!(A, b, n)
    for i in n:-1:1
        for j in i+1:n
            b[i] -= A[i, j] * b[j]
        end
        iszero(A[i, i]) && return false
        b[i] /= A[i, i]
        isfinite(b[i]) || return false
    end
    return true
end

function midpoint_dense!(w, work, k, p, time, α)
    A, b, jac = w.matrix, w.b, k.method.jacobian
    if jac === nothing
        midpoint_pack!(b, k.mid)
    else
        jac(A, k.mid, time)
    end
    for j in axes(A, 2)
        col = view(A, :, j)
        if jac === nothing
            fill!(col, zero(α))
            col[j] = one(α)
            midpoint_unpack!(w.direction, col)
            midpoint_product!(col, work, k, p, time, α, w.direction, abs(b[j]))
        else
            midpoint_product!(col, work, k, p, time, α, nothing, zero(α))
        end
        col[j] += one(α)
    end
    midpoint_pack!(b, k.residual)
    midpoint_eliminate!(A, b) || return false
    midpoint_unpack!(k.residual, b)
    return true
end

# One bounded GMRES cycle per inexact Newton update. Apply rotations
# as the Arnoldi columns arrive (Saad and Schultz, 1986, pp. 860–861).
function midpoint_gmres!(w, work, k, p, time, α)
    V, H, b, c, s = w.basis, w.matrix, w.b, w.cosine, w.sine
    v = midpoint_pack!(view(V, :, 1), k.residual)
    β = norm(v)
    isfinite(β) && !iszero(β) || return false
    v ./= β
    fill!(b, zero(α))
    b[1] = β
    m = length(c)
    for j in 1:m
        q, z = view(V, :, j), view(V, :, j+1)
        midpoint_unpack!(w.direction, q)
        midpoint_product!(z, work, k, p, time, α, w.direction, largest(k.mid))
        z .+= q
        for i in 1:j
            v = view(V, :, i)
            H[i, j] = dot(v, z)
            z .-= H[i, j] .* v
        end
        d = norm(z)
        for i in 1:j-1
            x, y = H[i, j], H[i+1, j]
            H[i, j], H[i+1, j] = c[i]*x + s[i]*y, c[i]*y - s[i]*x
        end
        r = hypot(H[j, j], d)
        isfinite(r) && !iszero(r) || return false
        c[j], s[j] = H[j, j]/r, d/r
        H[j, j] = r
        b[j], b[j+1] = c[j]*b[j], -s[j]*b[j]
        if abs(b[j+1]) <= sqrt(eps(typeof(α))) * β || j == m
            midpoint_backsolve!(H, b, j) || return false
            zero_state!(k.residual)
            for i in 1:j
                midpoint_unpack!(w.direction, view(V, :, i))
                add_state!(k.residual, b[i], w.direction)
            end
            return true
        end
        z ./= d
    end
    return false
end

function trial!(out, err, k::MidpointStages, p::SemilinearProblem, u, t::StepTimes, h, keep::Bool)
    α = h/2
    time = stage_time(t, one(h)/2, h)
    m = k.method
    fixed = m.solver === :fixedpoint || (m.solver === :auto && m.jacobian === nothing)
    apply_linear!(k.linear, p.linear, u)
    copy_state!(k.mid, u)
    scale, previous = largest(u), oftype(h, Inf)
    for iter in 0:m.maxiter
        p.nonlinear!(only(k.rates), k.mid, time)
        each_field((b, l, f) -> (b .= α .* (l .+ f)), k.rhs, k.linear, only(k.rates))
        # The solved quantity is the proposed increment m − u.
        solve_shifted!(out, p.linear, α, k.rhs; cache = k.cache)
        each_field((r, d, y, x) -> (r .= d .- (y .- x)), k.residual, out, k.mid, u)
        r = largest(k.residual)
        isfinite(r) || break
        if r <= k.tol * max(scale, largest(k.mid))
            each_field((d, x) -> (d .= x .+ 2 .* d), out, u)
            return out
        end
        iter == m.maxiter && break
        if fixed && m.solver === :auto && iter > 0 && (r >= previous/2 || iter >= m.maxiter ÷ 2)
            fixed = false
        end
        previous = r
        if fixed
            each_field((y, x, d) -> (y .= x .+ d), k.mid, u, out)
        else
            k.newton === nothing && (k.newton = midpoint_workspace(k, time))
            w = k.newton
            ok = isempty(w.cosine) ? midpoint_dense!(w, out, k, p, time, α) :
                                    midpoint_gmres!(w, out, k, p, time, α)
            ok || break
            add_state!(k.mid, one(h), k.residual)
        end
    end
    throw(DomainError(h, "implicit midpoint failed to converge at t = $time within $(m.maxiter) iterations. " *
                         "Reduce the step, check the Jacobian of N or raise maxiter."))
end
