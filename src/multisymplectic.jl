# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export MultiSymplecticProblem, PreissmannBox, multisymplectic_residual

"""
    MultiSymplecticProblem(M, K, gradS!; dx, bc = :periodic, energy = nothing,
                           momentum = nothing, model = nothing, vectorized = nothing)

Represent a Hamiltonian field equation in one space dimension,

    M z_t + K z_x = ∇S(z).

The constant real matrices `M` and `K` must be skew-symmetric of the same
size `d × d`. The real state `Z` holds a node in each column on a uniform
periodic grid with spacing `dx > 0`. Omit the repeated endpoint. The last
cell joins the last node to the first. See [Bridges and Reich (2001)](@cite:Bridges2001),
p. 186, equations (1.15)–(1.17), and their
[spectral formulation (2001)](@cite:Bridges2001a), p. 492.

The callback `gradS!(out, z)` writes every component of the gradient at a
cell centre without changing `z`. A callback specialized on matrices may
instead act on all columns independently. Set `vectorized = true` for an
untyped matrix callback. Each call counts as one evaluation. Optional
`energy(Z)` and `momentum(Z)` measure global quantities. Use `model` to
identify parameters on restart. The default method is [`PreissmannBox`](@ref).

For the nonlinear wave equation `u_tt − u_xx = −V′(u)`, take
`z = (u, v, w)` with `v = u_t`, `w = u_x` and
`S = V(u) + (v² − w²)/2`. The following sine-Gordon example changes
the sign of the third variable of [Moore and Reich (2003)](@cite:Moore2003a),
p. 400, to use the positive spatial derivative.

```jldoctest
julia> using WaveTimeSteppers

julia> M = [0 -1 0; 1 0 0; 0 0 0]; K = [0 0 1; 0 0 0; -1 0 0];

julia> gradient!(g,z) = (g[1] = sin(z[1]); g[2] = z[2]; g[3] = -z[3]);

julia> wave = MultiSymplecticProblem(M, K, gradient!; dx = 0.2);

julia> Z = zeros(3, 9); Z[1,:] .= 0.4;

julia> evolve!(Z, wave, 0.1; step = 0.05);

julia> all(Z[2,:] .< 0) && maximum(abs, Z[3,:]) < 1e-13
true
```

For the equation of [Korteweg and de Vries (1895)](@cite:Korteweg1895),
p. 423, normalize to `u_t + u u_x + u_xxx = 0`. In equation (7) of
[Ascher and McLachlan (2004)](@cite:Ascher2004), preprint p. 5,
take `ν = −1` and `V = −u³/6`. The variables `(φ, u, v, w)` obey
`φ_x = u`, `v = u_x` and `w_x = −u_t/2`. The potential is
`S = u w − u³/6 − v²/2`. A periodic primitive requires zero mean for
the initial elevation. Its additive constant is free.

```jldoctest
julia> using WaveTimeSteppers

julia> M = [0 -0.5 0 0; 0.5 0 0 0; 0 0 0 0; 0 0 0 0];

julia> K = [0 0 0 -1; 0 0 1 0; 0 -1 0 0; 1 0 0 0];

julia> kdv!(g,z) = (g[1] = 0; g[2] = z[4] - z[2]^2/2; g[3] = -z[3]; g[4] = z[2]);

julia> wave = MultiSymplecticProblem(M, K, kdv!; dx = 2π/9);

julia> Z = zeros(4, 9); Z[2,1:2] .= [0.1, -0.1];

julia> step!(Z, TimeStepper(wave, Z), 0.01);

julia> abs(sum(Z[2,:])) < 1e-13
true
```

For `i ψ_t + ψ_xx + a |ψ|² ψ = 0` take `ψ = p + i q` and
`z = (p, q, p_x, q_x)` as in [Chen and Qin (2001)](@cite:Chen2001),
p. 194, equation (1.8). Positive `a` gives focusing and negative `a`
defocusing. A spatially uniform solution rotates with constant modulus.

```jldoctest
julia> using WaveTimeSteppers

julia> M = [0 1 0 0; -1 0 0 0; 0 0 0 0; 0 0 0 0];

julia> K = [0 0 -1 0; 0 0 0 -1; 1 0 0 0; 0 1 0 0];

julia> function cubic!(g,z)
           a = 2
           r = a*(z[1]^2 + z[2]^2)
           g[1], g[2], g[3], g[4] = r*z[1], r*z[2], z[3], z[4]
       end;

julia> nls = MultiSymplecticProblem(M, K, cubic!; dx = 1.0);

julia> Z = zeros(4, 5); Z[1,:] .= 1;

julia> step!(Z, TimeStepper(nls, Z), 0.05);

julia> Z[2,1] > 0 && abs(hypot(Z[1,1], Z[2,1]) - 1) < 1e-13
true
```
"""
struct MultiSymplecticProblem{A,B,F,D,E,P,L} <: AbstractTimeProblem
    M::A
    K::B
    gradS!::F
    dx::D
    bc::Symbol
    energy::E
    momentum::P
    model::L
    vectorized::Union{Nothing,Bool}
    evaluations::Base.RefValue{Int}
end

function MultiSymplecticProblem(M, K, gradS!; dx, bc = :periodic, energy = nothing,
                                momentum = nothing, model = nothing, vectorized = nothing)
    bc === :periodic || throw(ArgumentError("use bc = :periodic and omit the repeated endpoint"))
    dx isa Real && isfinite(dx) && dx > 0 || throw(ArgumentError("give a positive finite grid spacing dx"))
    vectorized isa Union{Bool,Nothing} || throw(ArgumentError("set vectorized to true, false or nothing"))
    gradS! === nothing && throw(ArgumentError("supply a gradient callback gradS!(out, z)"))
    for (name, A) in (("M", M), ("K", K))
        A isa AbstractMatrix{<:Real} && !isempty(A) && size(A, 1) == size(A, 2) ||
            throw(ArgumentError("give a nonempty real square matrix for $name"))
        all(isfinite, A) && A == -transpose(A) ||
            throw(ArgumentError("give a finite skew-symmetric matrix for $name"))
    end
    size(M) == size(K) || throw(DimensionMismatch("use the same dimensions for M and K"))
    return MultiSymplecticProblem(M, K, gradS!, dx, bc, energy, momentum, model, vectorized, Ref(0))
end
problem_linear(::MultiSymplecticProblem) = DiagonalLinear()
problem_energy(p::MultiSymplecticProblem) = p.energy
problem_model(p::MultiSymplecticProblem) = p.model
problem_evaluations(p::MultiSymplecticProblem) = p.evaluations[]
default_method(::MultiSymplecticProblem) = PreissmannBox()
Base.show(io::IO, p::MultiSymplecticProblem) =
    print(io, "MultiSymplecticProblem with ", size(p.M, 1), " fields on a periodic grid, dx = ", p.dx)

function _box_grid(p, Z)
    Z isa AbstractMatrix{<:Real} || throw(ArgumentError(
        "give PreissmannBox a real matrix with one column per spatial node"))
    Base.require_one_based_indexing(Z)
    size(Z, 1) == size(p.M, 1) && size(Z, 2) >= 2 || throw(DimensionMismatch(
        "give a state with $(size(p.M, 1)) rows and at least two distinct periodic nodes"))
    return size(Z)
end

function adapt_problem(p::MultiSymplecticProblem, Z)
    _box_grid(p, Z)
    T = eltype(Z)
    vectorized = something(p.vectorized, !applicable(p.gradS!, Vector{T}(undef, size(Z,1)), Vector{T}(undef, size(Z,1))))
    return MultiSymplecticProblem(Matrix{T}(p.M), Matrix{T}(p.K), p.gradS!;
                                  dx = T(p.dx), p.bc, p.energy, p.momentum, p.model, vectorized)
end

"""
    PreissmannBox(; tol = nothing, maxiter = 30)

Advance a [`MultiSymplecticProblem`](@ref) by implicit midpoint in space
and time. At each cell, difference the two spatial averages in time and
the two temporal averages in space. Evaluate the gradient at the average
of all four corners. The centred scheme is second order in both variables
for smooth solutions. See [Bridges and Reich (2001)](@cite:Bridges2001),
p. 190, equations (2.25)–(2.29), and [Frank, Moore and Reich (2006)](@cite:Frank2006),
preprint pp. 5–6. For the KdV equation the step solves the four-field
system before elimination, as discussed by [Ascher and McLachlan (2005)](@cite:Ascher2005),
pp. 91–92.

Newton iteration uses centred differences of the local gradient and
a dense periodic Jacobian, intended for moderate grids. A free variable
in a singular system retains its current value during a correction. All
cell equations must still hold. Prefer an odd number of nodes when the
spatial matrix has a nullspace, since averaging can hide an alternating
mode. Supply consistent initial data for algebraic constraints.

The tolerance defaults to `16eps(T)` for the residual multiplied by the time
step, scaled homogeneously by the magnitudes of the terms. If the
solve fails, check the constraints and shorten the step. The local
conservation law concerns tangent solutions, see [`multisymplectic_residual`](@ref).

```jldoctest
julia> using WaveTimeSteppers

julia> M = [0 -1; 1 0]; K = zeros(2, 2);

julia> p = MultiSymplecticProblem(M, K, copyto!; dx = 1);

julia> Z = [1.0 1 1; 0 0 0];

julia> step!(Z, TimeStepper(p, Z; method = PreissmannBox()), 0.5);

julia> Z[:,1] ≈ [15/17, -8/17]
true
```
"""
struct PreissmannBox{R} <: TimeMethod
    tol::R
    maxiter::Int
    function PreissmannBox(; tol = nothing, maxiter = 30)
        _geometric_options(tol, maxiter)
        return new{typeof(tol)}(tol, Int(maxiter))
    end
end
method_order(::PreissmannBox) = 2
has_error_estimate(::PreissmannBox) = false
needs_rotation(::PreissmannBox) = false
allows_noise(::PreissmannBox) = false
allows_relaxation(::PreissmannBox) = false
is_time_symmetric(::PreissmannBox) = true
Base.show(io::IO, m::PreissmannBox) =
    print(io, "PreissmannBox(tol = ", m.tol, ", maxiter = ", m.maxiter, ")")

struct _BoxStages{T} <: _GeometricStages
    tol::T
    maxiter::Int
    increment::Matrix{T}
    centre::Matrix{T}
    gradient::Matrix{T}
    perturbed::Matrix{T}
    plus::Matrix{T}
    minus::Matrix{T}
    input::Vector{T}
    output::Vector{T}
    jacobian::Matrix{T}
    rhs::Vector{T}
    free::Vector{Bool}
end

function make_kernel(m::PreissmannBox, p::AbstractTimeProblem, Z)
    p isa MultiSymplecticProblem || throw(ArgumentError("use PreissmannBox with a MultiSymplecticProblem"))
    T, d, n = eltype(Z), size(Z,1), size(Z,2)
    grid() = Matrix{T}(undef, d, n)
    return _BoxStages(_geometric_tol(T, m.tol), m.maxiter, grid(), grid(), grid(),
                      grid(), grid(), grid(), zeros(T, d), zeros(T, d),
                      zeros(T, d*n, d*n), zeros(T, d*n), fill(false, d*n))
end

make_kernel(::Union{LawsonMethod,ExponentialMethod,LawsonAdamsBashforth}, ::MultiSymplecticProblem, Z) =
    throw(ArgumentError("choose PreissmannBox for a MultiSymplecticProblem"))

function _box_gradient!(G, k, p, X)
    d, n = size(X)
    if p.vectorized
        p.evaluations[] += 1
        fill!(G, eltype(G)(NaN))
        p.gradS!(G, X)
    else
        for j in 1:n
            p.evaluations[] += 1
            copyto!(k.input, 1, X, (j-1)*d + 1, d)
            fill!(k.output, eltype(G)(NaN))
            p.gradS!(k.output, k.input)
            copyto!(G, (j-1)*d + 1, k.output, 1, d)
        end
    end
    all(isfinite, G) || throw(ArgumentError("fill every entry of gradS! with a finite value at each cell centre"))
    return G
end

# Form the negative residual times h. Use increments for temporal differences
# so that the subtraction of two large, close endpoint values is avoided.
function _box_defect!(k, p, Z, h)
    d, n = size(Z)
    Δ = k.increment
    for j in 1:n
        l = j == n ? 1 : j + 1
        for a in 1:d
            k.centre[a,j] = (Z[a,j] + Z[a,l])/2 + (Δ[a,j] + Δ[a,l])/4
        end
    end
    g = _box_gradient!(k.gradient, k, p, k.centre)
    max_r = zero(h)
    scale = zero(h)
    for j in 1:n
        l = j == n ? 1 : j + 1
        for a in 1:d
            time, space = zero(h), zero(h)
            for b in 1:d
                time += p.M[a,b] * (Δ[b,j] + Δ[b,l])/2
                space += p.K[a,b] * ((Z[b,l] - Z[b,j]) + (Δ[b,l] - Δ[b,j])/2)
            end
            space *= h/p.dx
            source = h*g[a,j]
            r = source - time - space
            k.rhs[(j-1)*d+a] = r
            max_r = max(max_r, abs(r))
            scale = max(scale, abs(source), abs(time), abs(space))
        end
    end
    return iszero(max_r) ? zero(h) : (iszero(scale) ? oftype(h, Inf) : max_r / scale)
end

# All columns represent independent evaluations of the same pointwise
# gradient. Perturb one component at all centres in a single sweep.
function _box_jacobian!(k, p, h)
    d, n = size(k.centre)
    T = typeof(h)
    scale = cbrt(eps(T))
    cscale = maximum(abs, k.centre; init = zero(T))
    iszero(cscale) && (cscale = one(T))
    copyto!(k.perturbed, k.centre)
    fill!(k.jacobian, zero(T))
    for b in 1:d
        for sign in (1, -1)
            for j in 1:n
                z = k.centre[b,j]
                k.perturbed[b,j] = z + sign*scale*max(cscale, abs(z))
            end
            _box_gradient!(sign == 1 ? k.plus : k.minus, k, p, k.perturbed)
        end
        for j in 1:n
            l = j == n ? 1 : j + 1
            z = k.centre[b,j]
            δ = scale*max(cscale, abs(z))
            width = (z + δ) - (z - δ)
            k.perturbed[b,j] = z
            for a in 1:d
                H = (k.plus[a,j] - k.minus[a,j]) / width
                centre = p.M[a,b]/2 - h*H/4
                edge = h*p.K[a,b]/(2p.dx)
                row = (j-1)*d + a
                k.jacobian[row,(j-1)*d+b] = centre - edge
                k.jacobian[row,(l-1)*d+b] = centre + edge
            end
        end
    end
    return k.jacobian
end

function trial!(out, err, k::_BoxStages, p, Z, t, h, keep::Bool)
    fill!(k.increment, zero(h))
    for iteration in 0:k.maxiter
        defect = _box_defect!(k, p, Z, h)
        if defect <= k.tol
            out .= Z .+ k.increment
            return out
        end
        iteration == k.maxiter && break
        _box_jacobian!(k, p, h)
        _geometric_solve!(k.jacobian, k.rhs, k.free)
        for i in eachindex(k.rhs)
            k.increment[i] += k.rhs[i]
        end
    end
    throw(DomainError(h, "PreissmannBox failed to solve every cell at t = $(t.first), check periodic constraints, shorten the step or increase maxiter"))
end

"""
    multisymplectic_residual(prob, Z_prev, Z_next, dZ1_prev, dZ1_next,
                             dZ2_prev, dZ2_next, dt)

Return one signed conservation defect per periodic cell of a
[`PreissmannBox`](@ref) step, starting with the cell from node one to
node two. Supply both endpoint states and two solutions `U, V` of the
linearized box equations on the same grid. The states give the geometry
of the data. Only the variations enter the two-forms for constant `M, K`.

With `ω(U,V) = ⟨M U,V⟩` and `κ(U,V) = ⟨K U,V⟩`, compute

    Rⱼ = (ω_top − ω_bottom)/dt + (κ_right − κ_left)/dx.

Average each variation along an edge before evaluating its two-form.
The result vanishes in exact arithmetic for tangent solutions by
[Bridges and Reich (2001)](@cite:Bridges2001), Theorem 1, p. 190.
In floating point the differences can amplify errors by the reciprocals
of the time and space increments.

```jldoctest
julia> using WaveTimeSteppers

julia> p = MultiSymplecticProblem([0 -1; 1 0], zeros(2,2), copyto!; dx = 1);

julia> Z = zeros(2,3); U = [1.0 1 1; 0 0 0]; V = [0.0 0 0; 1 1 1];

julia> advance(A) = step!(copy(A), TimeStepper(p, A), 0.25);

julia> maximum(abs, multisymplectic_residual(p, Z, Z, U, advance(U), V, advance(V), 0.25)) < 1e-14
true
```
"""
function multisymplectic_residual(p::MultiSymplecticProblem, Z0, Z1, U0, U1, V0, V1, dt::Real)
    d, n = _box_grid(p, Z0)
    fields = (Z0, Z1, U0, U1, V0, V1)
    all(X -> X isa AbstractMatrix{<:Real} && axes(X) == axes(Z0), fields) ||
        throw(DimensionMismatch("give all states and variations on the same real d × N grid"))
    isfinite(dt) && !iszero(dt) || throw(ArgumentError("give a nonzero finite time increment dt"))
    T = float(promote_type(map(eltype, fields)..., eltype(p.M), eltype(p.K), typeof(dt), typeof(p.dx)))
    R = Vector{T}(undef, n)
    for j in 1:n
        l = j == n ? 1 : j + 1
        time, space = zero(T), zero(T)
        for a in 1:d, b in 1:d
            top = (T(U1[b,j]) + U1[b,l]) * (T(V1[a,j]) + V1[a,l])
            bottom = (T(U0[b,j]) + U0[b,l]) * (T(V0[a,j]) + V0[a,l])
            right = (T(U0[b,l]) + U1[b,l]) * (T(V0[a,l]) + V1[a,l])
            left = (T(U0[b,j]) + U1[b,j]) * (T(V0[a,j]) + V1[a,j])
            time += p.M[a,b] * (top - bottom)
            space += p.K[a,b] * (right - left)
        end
        R[j] = (time/dt + space/p.dx)/4
    end
    return R
end
