# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export SDC

"""
    SDC(; nodes = :lobatto, num_nodes = 4, sweeps = 4, scheme = :imex)

Advance a semilinear equation by spectral deferred correction. An Euler
prediction gives values at the quadrature nodes. Each sweep integrates
the interpolated rates and corrects the differences between consecutive
values. See [Dutt, Greengard and Rokhlin (1998)](@cite:Dutt1998), §§2 and 4,
and [Minion (2003)](@cite:Minion2003), §3.1, equations (10) and (12).

Choose `:explicit` for forward Euler on the whole rate, `:imex` for backward
Euler on the linear part and forward Euler on the remainder, or `:implicit`
for backward Euler on both. The last choice iterates the nonlinear term
to a fixed point and requires a contractive iteration. Without a linear
part, the first two choices coincide.

For smooth solutions the nominal endpoint order is one plus the number
of sweeps, limited by the quadrature order. With M nodes the limits are
`2M − 2` for `:lobatto`, `2M − 1` for right `:radau` and `2M` for
`:legendre`. The step includes both ends even when the quadrature omits
one. The difference between the last two endpoint values estimates the
last correction. It can vanish before the quadrature error does, in
particular for a prescribed forcing. Check by refining the step.
Use equal steps when `sweeps = 0`.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> (r .= -u .^ 2));

julia> u = [1.0];

julia> evolve!(u, p, 1.0; method = SDC(), step = 1/32);

julia> abs(u[1] - 0.5) < 1e-8
true
```
"""
struct SDC <: TimeMethod
    nodes::Symbol
    num_nodes::Int
    sweeps::Int
    scheme::Symbol
    function SDC(; nodes = :lobatto, num_nodes::Integer = 4, sweeps::Integer = 4, scheme = :imex)
        nodes in (:lobatto, :radau, :legendre) ||
            throw(ArgumentError("choose :lobatto, :radau or :legendre nodes"))
        num_nodes >= (nodes === :lobatto ? 2 : 1) ||
            throw(ArgumentError("use at least two Lobatto nodes or one Radau or Legendre node"))
        sweeps >= 0 || throw(ArgumentError("choose a nonnegative number of SDC sweeps"))
        scheme in (:explicit, :implicit, :imex) ||
            throw(ArgumentError("choose :explicit, :implicit or :imex for the Euler sweep"))
        new(nodes, num_nodes, sweeps, scheme)
    end
end

function Base.show(io::IO, m::SDC)
    print(io, "SDC(nodes = :", m.nodes, ", num_nodes = ", m.num_nodes,
          ", sweeps = ", m.sweeps, ", scheme = :", m.scheme, ")")
end

needs_rotation(::SDC) = false
method_order(m::SDC) = min(1 + m.sweeps, 2m.num_nodes -
                           (m.nodes === :lobatto ? 2 : m.nodes === :radau ? 1 : 0))
has_error_estimate(m::SDC) = m.sweeps > 0

struct SDCStages{T,S,F}
    method::SDC
    scheme::Symbol
    c::Vector{T}
    weights::Matrix{T}
    shifts::Vector{F}
    full::Vector{S}
    rates::Vector{S}
    increments::Vector{S}
    rhs::S
    guess::S
    work::S
    known::Base.RefValue{Bool}
end

function make_kernel(m::SDC, L::LinearPart, u)
    T = real_type(u)
    rule = m.nodes === :lobatto ? gauss_lobatto :
           m.nodes === :radau ? gauss_radau_right : gauss_legendre
    x, b = rule(T, m.num_nodes)
    # Extend the integration matrix to both ends. The added columns have
    # zero quadrature weight but participate in the Euler corrections.
    offset = Int(!iszero(first(x)))
    c = copy(x)
    offset == 1 && pushfirst!(c, zero(T))
    isone(last(c)) || push!(c, one(T))
    n = length(c)
    q = zeros(T, n, n)
    j = (offset + 1):(offset + length(x))
    q[j, j] .= spectral_integration_matrix(x)
    q[end, j] .= b
    scheme = m.scheme === :imex && !has_linear(L) ? :explicit : m.scheme
    SDCStages(m, scheme, c, diff(q; dims = 1), [ShiftedCache(T) for _ in 1:n-1],
              [new_state(u) for _ in c], [new_state(u) for _ in c],
              [new_state(u) for _ in 1:n-1], new_state(u), new_state(u), new_state(u), Ref(false))
end

method_order(k::SDCStages) = method_order(k.method)
error_order(k::SDCStages) = has_error_estimate(k.method) ? method_order(k.method) : 0
accept!(k::SDCStages, L, u, v, h, reusable) = forget!(k)
forget!(k::SDCStages) = (k.known[] = false; nothing)
probe_problem!(u, s::TimeStepper, ::SDCStages) = check_problem!(u, s)

function start_rate!(k::SDCStages, p, u, t, keep::Bool)
    keep && k.known[] || p.nonlinear!(k.rates[1], u, t)
    k.known[] = keep
    k.rates[1]
end

# Complete all the old-sweep integrals before replacing any rates. Each
# increment also subtracts the Euler contribution from the old sweep.
function sdc_increments!(k, h)
    for i in eachindex(k.increments)
        d = zero_state!(k.increments[i])
        for j in eachindex(k.full)
            w = k.weights[i, j]
            iszero(w) || add_state!(d, h * w, k.full[j])
        end
        a = h * (k.c[i+1] - k.c[i])
        add_state!(d, -a, k.full[k.scheme === :explicit ? i : i+1])
        if k.scheme === :imex
            add_state!(d, a, k.rates[i+1])
            add_state!(d, -a, k.rates[i])
        end
    end
end

# Solve v = (I − aL)⁻¹ (rhs + a N(v,t)). Keep the right-hand side
# separate from the destination for user-supplied operator solves.
function sdc_picard!(v, k, p, a, t, cache)
    T = typeof(a)
    for _ in 1:max(32, precision(T))
        copy_state!(k.guess, v)
        p.nonlinear!(k.work, k.guess, t)
        each_field((r, f) -> (f .= r .+ a .* f), k.rhs, k.work)
        solve_shifted!(v, p.linear, a, k.work; cache)
        each_field((r, f) -> (f .-= r), v, k.guess)
        finite_state(v) || return false
        largest(k.guess) <= 8eps(T) * max(largest(v), largest(k.rhs)) && return true
    end
    return false
end

function trial!(v, est, k::SDCStages, p::SemilinearProblem, u, t, h, keep)
    start_rate!(k, p, u, t.first, keep)
    shifts = !keep && p.linear isa MatrixLinear ?
             [ShiftedCache(typeof(h)) for _ in k.shifts] : k.shifts
    apply_linear!(k.full[1], p.linear, u)
    add_state!(k.full[1], one(h), k.rates[1])
    for sweep in 0:k.method.sweeps
        if sweep > 0
            sweep == k.method.sweeps && est !== nothing && copy_state!(est, v)
            sdc_increments!(k, h)
        end
        copy_state!(v, u)
        for i in eachindex(k.increments)
            a = h * (k.c[i+1] - k.c[i])
            time = stage_time(t, k.c[i+1], h)
            copy_state!(k.rhs, v)
            sweep > 0 && add_state!(k.rhs, one(h), k.increments[i])
            if k.scheme === :explicit
                add_state!(copy_state!(v, k.rhs), a, k.full[i])
            elseif k.scheme === :imex
                add_state!(k.rhs, a, k.rates[i])
                solve_shifted!(v, p.linear, a, k.rhs; cache = shifts[i])
            elseif !sdc_picard!(v, k, p, a, time, shifts[i])
                est === nothing && throw(DomainError(a,
                    "the implicit SDC iteration did not converge, shorten the step or move stiffness into L"))
                each_field(x -> fill!(x, oftype(h, Inf)), est)
                return v
            end
            p.nonlinear!(k.rates[i+1], v, time)
            apply_linear!(k.full[i+1], p.linear, v)
            add_state!(k.full[i+1], one(h), k.rates[i+1])
        end
    end
    est === nothing || each_field((e, x) -> (e .= x .- e), est, v)
    return v
end
