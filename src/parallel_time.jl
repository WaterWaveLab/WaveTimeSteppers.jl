# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export Parareal, PararealResult, parareal!, ParaExp, ParaExpResult, paraexp!

"""
    Parareal(coarse, fine; slices, iterations = nothing, tol = nothing,
             fine_step = nothing, fine_rtol = nothing, coarse_step = nothing,
             parallel = false)

Divide the interval into `slices` equal parts and correct a sequential
coarse prediction with independent fine solves. This is the algorithm
of Lions, Maday and Turinici described by [Gander (2015)](@cite:Carraro2015),
pp. 79–82, equation (18), and [De Vuyst (2016)](@cite:DeVuyst2016), equation (17).

The default takes one coarse step and ten fine steps per slice. Give
positive upper bounds in time units to change them, or use `fine_rtol`
with an embedded fine method. Each slice starts a fresh integration.
Choose at most `slices` iterations or stop when the largest absolute
change over all boundary values is at most `tol`. With neither option
the result agrees with consecutive fine solves after at most `slices`
corrections. A tolerance on changes does not bound the error of the fine
method. With `parallel = true` use thread-safe deterministic callbacks.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> (r .= -u .^ 2));

julia> m = Parareal(ClassicalRK4(), TaylorMethod(); slices = 4);

julia> u = [1.0]; result = evolve!(u, p, 1.0; method = m);

julia> result.converged && abs(u[1] - 0.5) < 1e-12
true
```
"""
struct Parareal{G,F,A,H,R,B}
    coarse::G
    fine::F
    slices::Int
    iterations::Int
    tol::A
    fine_step::H
    fine_rtol::R
    coarse_step::B
    parallel::Bool
    function Parareal(coarse::TimeMethod, fine::TimeMethod; slices::Integer,
                      iterations = nothing, tol = nothing, fine_step = nothing,
                      fine_rtol = nothing, coarse_step = nothing, parallel::Bool = false)
        slices > 0 || throw(ArgumentError("choose a positive number of Parareal slices"))
        count = something(iterations, slices)
        count isa Integer && 0 <= count <= slices ||
            throw(ArgumentError("use an iteration count from zero through the number of slices"))
        tol === nothing || (tol isa Real && isfinite(tol) && tol >= 0) ||
            throw(ArgumentError("choose a finite nonnegative tolerance on Parareal changes"))
        fine_step === nothing || fine_rtol === nothing ||
            throw(ArgumentError("give either fine_step or fine_rtol"))
        for h in (coarse_step, fine_step, fine_rtol)
            h === nothing || (h isa Real && isfinite(h) && h > 0) ||
                throw(ArgumentError("give positive finite steps and a positive finite fine_rtol"))
        end
        fine_rtol === nothing || has_error_estimate(fine) ||
            throw(ArgumentError("use a fine method with an error estimate or specify fine_step"))
        new{typeof(coarse),typeof(fine),typeof(tol),typeof(fine_step),typeof(fine_rtol),typeof(coarse_step)}(
            coarse, fine, slices, count, tol, fine_step, fine_rtol, coarse_step, parallel)
    end
end

"""
    PararealResult

The result of [`parareal!`](@ref) holds the caller's `state`, final
`time`, number of `iterations`, `converged` flag and absolute changes
in `residuals`. The arrays `slab_times` and `slab_states` include the
initial point and independent copies of every boundary state. The
counts `coarse_evaluations` and `fine_evaluations` measure calls to the
remainder. See [Gander (2015)](@cite:Carraro2015), §2.5.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> fill!(r, 1));

julia> result = parareal!([0.0], p, 1, Parareal(ClassicalRK4(), ClassicalRK4(); slices = 2));

julia> result isa PararealResult && result.slab_times == [0, 0.5, 1]
true
```
"""
struct PararealResult{S,C,T,U}
    state::S
    time::C
    iterations::Int
    converged::Bool
    residuals::Vector{T}
    slab_times::Vector{C}
    slab_states::Vector{U}
    coarse_evaluations::Int
    fine_evaluations::Int
end

"""
    parareal!(u, problem, span, config::Parareal; start_time = 0)
    parareal!(u, problem, span; coarse, fine, slices, options...)

Advance the state in place and return a [`PararealResult`](@ref).
Supply a duration or an endpoint pair. The keyword `start_time` applies
only to a duration. The equivalent call is
`evolve!(u, problem, span; method = config)`. Inspect `converged` when
limiting iterations. The update follows [De Vuyst (2016)](@cite:DeVuyst2016),
p. 7. A stochastic forcing is incompatible with these deterministic solves.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> (r .= t));

julia> r = parareal!([0.0], p, (1, 2); coarse = ClassicalRK4(), fine = LawsonRK4(), slices = 3);

julia> r.state[1] ≈ 1.5
true
```
"""
function parareal!(u, p::SemilinearProblem, span, config::Parareal; start_time = nothing)
    start_time === nothing && return evolve!(u, p, span; method = config)
    evolve!(u, p, span; method = config, start_time)
end

function parareal!(u, p::SemilinearProblem, span; coarse, fine, start_time = nothing, kwargs...)
    parareal!(u, p, span, Parareal(coarse, fine; kwargs...); start_time)
end

function on_slices(f, parallel, indices)
    if parallel
        Threads.@threads for j in indices
            f(j)
        end
    else
        for j in indices
            f(j)
        end
    end
    return nothing
end

function coarse_solve!(v, p, a, b, m)
    h = something(m.coarse_step, abs(b - a))
    evolve!(v, p, (a, b); method = m.coarse, step = h).evaluations
end
function fine_solve!(v, p, a, b, m)
    if m.fine_rtol === nothing
        h = something(m.fine_step, abs(b - a) / 10)
        return evolve!(v, p, (a, b); method = m.fine, step = h).evaluations
    end
    evolve!(v, p, (a, b); method = m.fine, rtol = m.fine_rtol).evaluations
end

function run_slabs!(u, p, times, m::Parareal)
    n, T = m.slices, real_type(u)
    states = [duplicate(u) for _ in times]
    residuals = T[]
    if first(times) == last(times)
        return PararealResult(u, last(times), 0, true, residuals, times, states, 0, 0)
    end
    coarse = [new_state(u) for _ in 1:n]
    fine = [new_state(u) for _ in 1:n]
    counts = zeros(Int, n)
    ng = nf = 0
    for j in 1:n
        copy_state!(coarse[j], states[j])
        ng += coarse_solve!(coarse[j], p, times[j], times[j+1], m)
        copy_state!(states[j+1], coarse[j])
    end
    delta, updated = new_state(u), new_state(u)
    converged = false
    for iter in 1:m.iterations
        # The first iter − 1 slices already equal the serial fine solution.
        on_slices(m.parallel, iter:n) do j
            copy_state!(fine[j], states[j])
            counts[j] = fine_solve!(fine[j], p, times[j], times[j+1], m)
        end
        nf += sum(@view counts[iter:n])
        residual = zero(T)
        for j in iter:n
            # The first remaining fine solve starts from the exact prefix.
            # Copy it directly, avoiding a subtract-and-add roundoff error.
            if j > iter
                copy_state!(updated, states[j])
                ng += coarse_solve!(updated, p, times[j], times[j+1], m)
                copy_state!(delta, updated)
                add_state!(delta, -one(T), coarse[j])
                add_state!(fine[j], one(T), delta)
                copy_state!(coarse[j], updated)
            end
            copy_state!(delta, fine[j])
            add_state!(delta, -one(T), states[j+1])
            residual = max(residual, largest(delta))
            copy_state!(states[j+1], fine[j])
        end
        isfinite(residual) || throw(DomainError(residual,
            "the Parareal correction overflowed, shorten the slices or improve the coarse solver"))
        push!(residuals, residual)
        if iter == n || iszero(residual) || (m.tol !== nothing && residual <= m.tol)
            converged = true
            break
        end
    end
    copy_state!(u, last(states))
    PararealResult(u, last(times), length(residuals), converged, residuals, times, states, ng, nf)
end

"""
    ParaExp(integrator; slices, substeps = 10, parallel = false)

Solve `u′ = L u + g(t)` by the superposition of
[Gander and Güttel (2013)](@cite:Gander2013), §2. On each of the `slices` intervals,
advance from zero with `substeps` equal steps of `integrator`. Propagate
each contribution and the original initial value to the final time with
the exponential of the constant linear part. This requires no correction
iteration. The local integration errors are transported by the same
exponentials, so amplification is possible.

Use `DiagonalLinear` or `PairLinear` with an exponential or ordinary
integrator. A small `MatrixLinear` also accepts [`SDC`](@ref),
[`TaylorMethod`](@ref), [`ClassicalRK4`](@ref), [`LawsonRK4`](@ref)
and [`ETDRK4`](@ref). For a prescribed force the two midpoint rates
coincide in the formulas of [Lawson (1967)](@cite:Lawson1967), equation
(3.3), with the classical weights in [Hairer et al. (1993)](@cite:Hairer1993a),
p. 138, and [Cox and Matthews (2002)](@cite:Cox2002), equation (29).
The dense exponential implementations use that midpoint value once.
The remainder must be independent of the state. Comparisons at several
states and times can detect violations but cannot prove independence.
Use thread-safe deterministic callbacks with `parallel = true`.

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> fill!(r, 1), DiagonalLinear(-1));

julia> m = ParaExp(ETDRK4(); slices = 3);

julia> evolve!([0.0], p, 1; method = m).state[1] ≈ 1 - exp(-1)
true
```
"""
struct ParaExp{M}
    integrator::M
    slices::Int
    substeps::Int
    parallel::Bool
    function ParaExp(integrator::TimeMethod; slices::Integer, substeps::Integer = 10,
                     parallel::Bool = false)
        slices > 0 && substeps > 0 ||
            throw(ArgumentError("use positive numbers of ParaExp slices and substeps"))
        new{typeof(integrator)}(integrator, slices, substeps, parallel)
    end
end

"""
    ParaExpResult

The result of [`paraexp!`](@ref) records the caller's `state`, final
`time`, number of `slices`, forcing `evaluations` including validation,
and the complete `slab_times` and `slab_states` from the initial point
onwards. The states are independent copies of the superposed solution,
as in [De Vuyst (2016)](@cite:DeVuyst2016), equation (8).

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(-1));

julia> r = paraexp!([1.0], p, 1, ParaExp(LawsonRK4(); slices = 2));

julia> r isa ParaExpResult && r.slab_states[2][1] ≈ exp(-0.5)
true
```
"""
struct ParaExpResult{S,C,U}
    state::S
    time::C
    slices::Int
    evaluations::Int
    slab_times::Vector{C}
    slab_states::Vector{U}
end

"""
    paraexp!(u, problem, span, config::ParaExp; start_time = 0)
    paraexp!(u, problem, span; integrator, slices, options...)

Advance a linear inhomogeneous problem and return a [`ParaExpResult`](@ref).
Supply a duration or an endpoint pair. The equivalent call is
`evolve!(u, problem, span; method = config)`. The independent exponential
contributions are summed in chronological order even in threaded runs.
See [Gander and Güttel (2013)](@cite:Gander2013), equations (2.1) to (2.3).

```jldoctest
julia> using WaveTimeSteppers

julia> p = SemilinearProblem((r, u, t) -> (r .= t), DiagonalLinear(-1));

julia> u = [0.0]; r = paraexp!(u, p, (0, 1); integrator = ETDRK4(), slices = 2);

julia> u[1] ≈ exp(-1) && r.time == 1
true
```
"""
function paraexp!(u, p::SemilinearProblem, span, config::ParaExp; start_time = nothing)
    start_time === nothing && return evolve!(u, p, span; method = config)
    evolve!(u, p, span; method = config, start_time)
end

function paraexp!(u, p::SemilinearProblem, span; integrator, start_time = nothing, kwargs...)
    paraexp!(u, p, span, ParaExp(integrator; kwargs...); start_time)
end

# Expose the same duration and endpoint conventions as evolve! without
# changing its restart path. Delegate every ordinary method to the shared
# implementation, retaining the low part of the clock and all keywords.
function advance!(u, p::SemilinearProblem, start::C, final::Moment{C}, unsure, ::Nothing;
                  method = default_method(p), kwargs...) where {C}
    if !(method isa Union{Parareal,ParaExp})
        return @invoke advance!(u, p::AbstractTimeProblem, start, final, unsure, nothing; method, kwargs...)
    end
    isempty(kwargs) || throw(ArgumentError(
        "put the step settings on the parallel solver and use its slab_states for samples"))
    p.noise === nothing || throw(ArgumentError("use a deterministic problem without noise for parallel time integration"))
    separate(u)
    any(isempty, components(u)) && throw(ArgumentError("supply nonempty fields for parallel time integration"))
    finite_state(u) || throw(ArgumentError("supply a finite initial state for parallel time integration"))
    width = final - Moment(start)
    isfinite(width) || throw(ArgumentError("supply two finite times with a finite difference"))
    times = [start + width * (C(i) / method.slices) for i in 0:method.slices]
    times[end] = final.t
    iszero(width) || all(i -> sign(times[i+1] - times[i]) == sign(width), 1:method.slices) ||
        throw(ArgumentError("the clock cannot separate the slab boundaries, reduce slices or shift the time origin"))
    run_slabs!(u, p, times, method)
end

# Check a nonuniform perturbation as well as the actual initial state.
# A pure forcing is identical at all three states, even at a zero crossing.
function check_paraexp_force(p, u, times)
    x = zero_state!(new_state(u))
    y, g, probe, initial = new_state(u), new_state(u), new_state(u), duplicate(u)
    for (field, a) in enumerate(components(y))
        for (j, i) in enumerate(eachindex(a))
            val = field + j / (length(a) + 1)
            a[i] = eltype(a) <: Complex ? Complex(val, (j + 1) / (length(a) + 2)) : val
        end
    end
    count = 0
    for j in 1:length(times)-1
        dt = times[j+1] - times[j]
        for t in (times[j], times[j] + dt * (37 // 100), times[j] + dt / 2, times[j+1])
            each_field(a -> fill!(a, NaN), g)
            p.nonlinear!(g, x, t)
            finite_state(g) || throw(ArgumentError("write every entry of the ParaExp forcing with finite values"))
            for state in (y, initial)
                each_field(a -> fill!(a, NaN), probe)
                p.nonlinear!(probe, state, t)
                same_state(g, probe) || throw(ArgumentError(
                    "ParaExp requires a state-independent forcing g(t), move linear terms into L or use Parareal"))
            end
            same_state(initial, u) && iszero(largest(x)) || throw(ArgumentError(
                "the ParaExp forcing must write only to its rate argument"))
            count += 3
        end
    end
    count
end

# Standard dense exp covers the machine floating-point types. For other
# precisions scale to norm at most 1/2 and sum the exponential series
# before squaring, so no eigenvectors or lower precision conversion enter.
function paraexp_matrix(A)
    eltype(A) <: Union{Float32,Float64,ComplexF32,ComplexF64} && return exp(A)
    T = real(eltype(A))
    sizeA = norm(A)
    isfinite(sizeA) || throw(ArgumentError("shorten the interval to keep the scaled matrix finite"))
    s = 0
    while sizeA > one(T)/2
        A = A ./ 2
        sizeA /= 2
        s += 1
    end
    E = Matrix{eltype(A)}(I, size(A))
    term = copy(E)
    for j in 1:precision(T)
        term = (term * A) ./ j
        E .+= term
        norm(term) <= eps(T)/2 && break
    end
    for _ in 1:s
        E = E * E
    end
    E
end

function paraexp_transport!(v, L::MatrixLinear, h)
    iszero(h) && return v
    x = vec(only(components(v)))
    copyto!(x, paraexp_matrix(h .* Matrix(L.matrix)) * x)
    v
end
function paraexp_transport!(v, L::Union{DiagonalLinear,PairLinear}, h)
    iszero(h) || rotate!(v, Rotation(L, v), L, h)
    v
end

function paraexp_local_problem(p, L, method)
    if L isa MatrixLinear && method isa ClassicalRK4
        # ClassicalRK4 uses no exponential but its shared Lawson storage
        # expects a diagonal part. Give it the full right-hand side.
        return SemilinearProblem() do rate, u, t
            p.nonlinear!(rate, u, t)
            add_linear!(rate, true, L, u)
        end
    end
    p
end

# For prescribed forcing the two middle stages are identical. The
# homogeneous action E and the three force weights are constant on a slab.
function paraexp_weights(::LawsonRK4, A)
    E = paraexp_matrix(A)
    E, E / 6, 2 * paraexp_matrix(A / 2) / 3, Matrix{eltype(A)}(I, size(A)) / 6
end

function paraexp_weights(::ETDRK4, A)
    # The top block row of the exponential is (E, φ₁, φ₂, φ₃).
    # Indeed, its j-th superdiagonal block in power k is A^(k−j)
    # for k ⩾ j and zero otherwise. This works for singular A too.
    n = size(A, 1)
    block = zeros(eltype(A), 4n, 4n)
    block[1:n, 1:n] .= A
    for i in 1:3n
        block[i,i+n] = one(eltype(A))
    end
    B = paraexp_matrix(block)
    E, f, g, q = (B[1:n, j*n+1:(j+1)*n] for j in 0:3)
    E, f - 3g + 4q, 4g - 8q, 4q - g
end

function paraexp_local!(v, p, L, method, a, b, n)
    evolve!(v, p, (a, b); method, step = abs(b - a) / n).evaluations
end

function paraexp_local!(v, p, L::MatrixLinear, method::Union{LawsonRK4,ETDRK4}, a, b, n)
    h = real_type(v)((b - a) / n)
    a != b && iszero(h) && throw(ArgumentError(
        "the ParaExp substep collapses to zero in $(real_type(v)) precision; use a wider state type, fewer substeps or a larger span"))
    E, W₀, Wₘ, W₁ = paraexp_weights(method, h .* Matrix(L.matrix))
    x = vec(only(components(v)))
    rate, next = new_state(v), similar(x)
    f = vec(only(components(rate)))
    for j in 1:n
        left = a + (b-a) * ((j-1) / oftype(a, n))
        right = j == n ? b : a + (b-a) * (j / oftype(a, n))
        mul!(next, E, x)
        for (t, weight) in ((left, W₀), (left + (right-left)/2, Wₘ), (right, W₁))
            p.nonlinear!(rate, v, t)
            mul!(next, weight, f, h, one(h))
        end
        copyto!(x, next)
    end
    3n
end

function run_slabs!(u, p, times, m::ParaExp)
    p.linear isa Union{DiagonalLinear,PairLinear,MatrixLinear} || throw(ArgumentError(
        "choose a diagonal, paired or matrix linear part for ParaExp"))
    L, T = adapt_linear(p.linear, u), real_type(u)
    n = m.slices
    states = [duplicate(u) for _ in times]
    if first(times) == last(times)
        return ParaExpResult(u, last(times), n, 0, times, states)
    end
    probes = check_paraexp_force(p, u, times)
    local_problem = paraexp_local_problem(p, L, m.integrator)
    parts = [zero_state!(new_state(u)) for _ in times]
    copy_state!(parts[1], u)
    counts = zeros(Int, n)
    # Type 1. Each solve owns its trajectory, stepper and evaluation count.
    on_slices(m.parallel, 1:n) do j
        a, b = times[j], times[j+1]
        counts[j] = paraexp_local!(parts[j+1], local_problem, L, m.integrator, a, b, m.substeps)
    end
    # Type 2. Transport every contribution directly to the final time.
    waves = [duplicate(x) for x in parts]
    on_slices(m.parallel, 1:n+1) do j
        paraexp_transport!(waves[j], L, T(last(times) - times[j]))
    end
    zero_state!(states[end])
    for wave in waves
        add_state!(states[end], one(T), wave)
    end
    # Recover intermediate values in linear work by the semigroup law.
    for j in 2:n
        copy_state!(states[j], states[j-1])
        paraexp_transport!(states[j], L, T(times[j] - times[j-1]))
        add_state!(states[j], one(T), parts[j])
    end
    all(finite_state, states) || throw(DomainError(last(times),
        "the propagated state overflowed, shorten the interval or check the growth of L"))
    copy_state!(u, last(states))
    ParaExpResult(u, last(times), n, probes + sum(counts), times, states)
end
