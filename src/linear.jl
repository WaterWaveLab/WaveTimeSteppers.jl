# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    LinearPart

The linear part `L` of `du/dt = L u + N(u, t)`: [`DiagonalLinear`](@ref),
[`PairLinear`](@ref) or [`NoLinear`](@ref).
"""
abstract type LinearPart end

"""
    DiagonalLinear(λ)
    DiagonalLinear(λ₁, λ₂, rest...)

The linear part that multiplies each entry of the state by its own number,
`(L u)ₖ = λₖ uₖ` (a diagonal instance of the semilinear form in [Hochbruck and Ostermann (2010)](@cite:Hochbruck2010), Eq. (2.1), p. 213). A dispersive wave of frequency `ωₖ` has `λₖ = −i ωₖ`, and a
damping rate `γₖ ⩾ 0` adds `−γₖ`. A mode with a positive real part grows.
With the usual Fourier coefficients the derivative `∂ₓ` multiplies mode `k` by
`ik`, so that the linear Korteweg–de Vries equation `u_t + u_xxx = 0` ([Korteweg and de Vries (1895)](@cite:Korteweg1895), Eq. (12), p. 428) has `λₖ = ik³`. A uniform current `U` adds `−ikU`.
Put it here: in `N` it can shorten the steps eightfold.

Give an array of the shape of the state, or one number for all its entries. For a
state of several fields, give one of these per field, in order, and `nothing` for
a field without linear part. The fields left out at the end have none either.

# Example

The cubic Schrödinger equation `i ψ_t + ½ ψ_xx + |ψ|² ψ = 0` in Fourier space
has `λₖ = −i k²/2`:

```jldoctest
julia> using WaveTimeSteppers

julia> k = [0, 1, 2, -2, -1];

julia> DiagonalLinear(-im .* k .^ 2 ./ 2)
DiagonalLinear on 1 field: 5 rates, real 0.0, imaginary from -2.0 to 0.0
```
"""
struct DiagonalLinear{R<:Tuple} <: LinearPart
    rates::R
    DiagonalLinear(rates::Union{Nothing,Number,AbstractArray{<:Number}}...) = new{typeof(rates)}(rates)
end

"""
    PairLinear(a, b, c, d)

The linear part that acts on the first two fields `(x, y)` of the state by a
2 × 2 matrix at each wavenumber,

    x′ = a x + b y,
    y′ = c x + d y.

Both fields must have the same shape and number type. Each matrix entry
is a number or an array of that shape. The linear water waves
`η′ = K ψ`, `ψ′ = −g η`, with `K = |k| tanh(|k| d)` in water of
depth `d` ([Zakharov (1968)](@cite:Zakharov1968), Eqs. (1.5) and (1.6), p. 190; [Craig and Sulem (1993)](@cite:Craig1993), Eq. (2.5), p. 75), are `PairLinear(0, K, -g, 0)`. Further fields have no linear part.

# Example

A wave 20 m long in 4 m of water comes back to its crest after a period, 3.88 s,
crossed in a single step:

```jldoctest
julia> using WaveTimeSteppers

julia> g, k, d = 9.81, 2π / 20, 4.0;

julia> K = k * tanh(k * d);

julia> zero!(rate, u, t) = foreach(x -> fill!(x, 0), rate);

julia> tank = SemilinearProblem(zero!, PairLinear(0, K, -g, 0));

julia> u = ([0.5], [0.0]);    # the elevation η and the potential ψ

julia> period = 2π / sqrt(g * K);

julia> step!(u, TimeStepper(tank, u), period);

julia> round(period; digits = 2), u[1] ≈ [0.5], abs(u[2][1]) < 1e-12
(3.88, true, true)
```
"""
struct PairLinear{A,B,C,D} <: LinearPart
    a::A
    b::B
    c::C
    d::D
    function PairLinear(a, b, c, d)
        all(x -> x isa Union{Number,AbstractArray{<:Number}}, (a, b, c, d)) || throw(ArgumentError(
            "the four entries of PairLinear are numbers or arrays of numbers"))
        return new{typeof(a),typeof(b),typeof(c),typeof(d)}(a, b, c, d)
    end
end

"""
    NoLinear()

The zero linear part of `du/dt = N(u, t)` ([Hochbruck and Ostermann (2010)](@cite:Hochbruck2010), Eq. (2.1), p. 213, with `L = 0`). Each plain Lawson Runge–Kutta method ([Lawson (1967)](@cite:Lawson1967)) then
reduces to the classical method of the same name. This is the default linear
part of [`SemilinearProblem`](@ref).

# Example

One step of [`LawsonRK4`](@ref) on `u′ = −u` gives the Taylor polynomial of the
exponential:

```jldoctest
julia> using WaveTimeSteppers

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u), NoLinear());

julia> u = [1.0];

julia> step!(u, TimeStepper(decay, u; method = LawsonRK4()), 0.5);

julia> u ≈ [1 - 1/2 + 1/8 - 1/48 + 1/384]
true
```
"""
struct NoLinear <: LinearPart end

# The operator in the number type and in the memory (processor or graphics card) of the state. ----------

adapt_linear(::NoLinear, u) = adapt_linear(DiagonalLinear(), u)

function adapt_linear(L::DiagonalLinear, u)
    fields = components(u)
    m, n = length(L.rates), length(fields)
    m <= n || throw(ArgumentError("DiagonalLinear holds rates for $m fields, and the state has only $n"))
    return DiagonalLinear(ntuple(i -> i <= m ? rate_like(L.rates[i], fields[i]) : nothing, n)...)
end

function adapt_linear(L::PairLinear, u)
    fields = components(u)
    length(fields) >= 2 || throw(ArgumentError(
        "PairLinear acts on two fields, and the state has one; give the two arrays as a pair, for example (η, zero(η))"))
    x, y = fields
    axes(x) == axes(y) && eltype(x) == eltype(y) || throw(DimensionMismatch(
        "the two fields of a PairLinear must have the same shape and number type (got $(size(x)) $(eltype(x)) and $(size(y)) $(eltype(y)))"))
    entries = (L.a, L.b, L.c, L.d)
    S = any(e -> eltype(e) <: Complex, entries) ? Complex{real(eltype(x))} : real(eltype(x))
    return PairLinear(map(e -> e isa Number ? checked_type(S, x)(e) : rate_like(e, x, S), entries)...)
end

rate_like(::Nothing, x) = nothing
rate_like(rate, x) = rate_like(rate, x, eltype(rate) <: Complex ? Complex{real(eltype(x))} : real(eltype(x)))
function rate_like(rate, x, S)
    checked_type(S, x)
    rate isa Number && return fill!(similar(x, S), rate)
    size(rate) == size(x) || throw(DimensionMismatch(
        "a linear rate of size $(size(rate)) cannot act on a field of size $(size(x)); " *
        "give one number, or an array of the size of the field"))
    return copyto!(similar(x, S), S.(rate))
end

function checked_type(S, x)
    S <: Complex && eltype(x) <: Real && throw(ArgumentError(
        "a complex linear rate cannot act on a real field; use a complex state, for example complex.(u)"))
    return S
end

has_linear(L::DiagonalLinear) = any(!isnothing, L.rates)
has_linear(::PairLinear) = true

# The smallest and the largest real part of the eigenvalues, with rounding errors set to zero. ----------

function growth_bounds(L::DiagonalLinear, ::Type{T}) where {T}
    low = high = zero(T)
    for λ in L.rates
        λ === nothing && continue
        low, high = min(low, minimum(real, λ)), max(high, maximum(real, λ))
    end
    return low, high
end

function growth_bounds(L::PairLinear, ::Type{T}) where {T}
    growth = pair_growth.(L.a, L.b, L.c, L.d)
    return min(zero(T), minimum(first, growth)), max(zero(T), maximum(last, growth))
end

@inline function pair_growth(a, b, c, d)
    m, δ = (a + d) / 2, (a - d) / 2
    y = δ * δ + b * c              # the eigenvalues are m ± √y
    r = y isa Real ? (y > 0 ? sqrt(y) : zero(y)) : abs(real(sqrt(y)))
    noise = 8 * eps(typeof(r)) * (abs(m) + sqrt(abs(y)))
    clean(v) = abs(v) <= noise ? zero(v) : v
    return clean(real(m) - r), clean(real(m) + r)
end

# Without growth or decay, and with a zero trace for a pair, exp(−hL) is made of the numbers of exp(hL).
is_rotation(L::DiagonalLinear, (low, high)) = low == 0 == high
is_rotation(L::PairLinear, (low, high)) = low == 0 == high && all(iszero, L.a .+ L.d)

# Functions of hL ---------------------------------------------------------------------------------------
#
# A function F(hL) is held as one array for each field of a diagonal part, or as one 2 × 2 block for
# each wavenumber of a pair. On a field without linear part it is the number F(0).

struct Block{S}
    a::S
    b::S
    c::S
    d::S
end
@inline first_row(E::Block, x, y) = E.a * x + E.b * y
@inline second_row(E::Block, x, y) = E.c * x + E.d * y
@inline inverse_first_row(E::Block, x, y) = E.d * x - E.b * y      # for a block of determinant one
@inline inverse_second_row(E::Block, x, y) = E.a * y - E.c * x

struct DiagonalFunction{A<:Tuple,T}
    arrays::A
    constant::T
end
struct PairFunction{B,T}
    blocks::B
    constant::T
end

allocate(L::DiagonalLinear, u, constant) =
    DiagonalFunction(map(λ -> λ === nothing ? nothing : similar(λ), L.rates), constant)
allocate(L::PairLinear, u, constant) =
    PairFunction(similar(first(components(u)), Block{promote_type(eltype(L.a), eltype(L.b))}), constant)

struct Exponential{T}
    c::T
end
@inline (f::Exponential)(z) = exp(f.c * z)

@inline assemble(W, E, O) = Block(E + O*W.δ, O*W.b, O*W.c, E - O*W.δ)

# Spectral weights for x ± r. The product (r + δ)(r − δ) = bc gives
# the smaller factor without subtraction, just as for the eigenvalues.
@inline function project(W, r)
    plus, minus = eigenvalues(r, W.δ, W.b * W.c)
    s = inv(2r)
    u, v = plus * s, minus * s
    return (p, q) -> begin
        O = (p - q) * s
        Block(p*u + q*v, O*W.b, O*W.c, p*v + q*u)
    end
end

# The block f(hM) for the exponential, DefectW, or the four or five φ functions together.
@inline function pair_block(f, h, a, b, c, d)
    t = f isa Exponential ? f.c : f isa DefectW ? one(h) : f
    a, b, c, d = t*(h*a), t*(h*b), t*(h*c), t*(h*d)
    x, δ = (a + d) / 2, (a - d) / 2
    y, D = δ * δ + b * c, a * d - b * c
    W = (; δ, b, c)
    f isa Exponential && return last(exp_pair(x, y, D, W))
    f isa DefectW && return only(phi_values(x, y, D, f, W))
    return phi_values(x, y, D, nothing, W)
end
@inline function pair_block(::Val{5}, t, h, a, b, c, d)
    a, b, c, d = t*(h*a), t*(h*b), t*(h*c), t*(h*d)
    x, δ = (a + d) / 2, (a - d) / 2
    y, D = δ * δ + b * c, a * d - b * c
    return phi_values(x, y, D, Val(5), (; δ, b, c))
end

# F ← f(hL)
function evaluate!(F::DiagonalFunction, L::DiagonalLinear, h, f)
    map((E, λ) -> (E === nothing || (E .= f.(h .* λ)); nothing), F.arrays, L.rates)
    return F
end
function evaluate!(F::PairFunction, L::PairLinear, h, f)
    F.blocks .= pair_block.(Ref(f), h, L.a, L.b, L.c, L.d)
    return F
end

# One temporary array of four or five values per mode serves all the stage times.
phi_storage(A, ::Val{N} = Val(4)) where {N} = similar(A, NTuple{N,eltype(A)})
phi_storage(::Nothing, ::Val{N} = Val(4)) where {N} = nothing
phi_storage(F::DiagonalFunction, n::Val = Val(4)) = map(A -> phi_storage(A, n), F.arrays)
phi_storage(F::PairFunction, n::Val = Val(4)) = phi_storage(F.blocks, n)

@inline prepare_phi_field!(A::AbstractArray{NTuple{4,T}}, λ, h, c) where {T} = (A .= phi_values.(c .* (h .* λ)); nothing)
@inline prepare_phi_field!(A::AbstractArray{NTuple{5,T}}, λ, h, c) where {T} = (A .= phi_values5.(c .* (h .* λ)); nothing)
@inline prepare_phi_field!(::Nothing, λ, h, c) = nothing
function prepare_phi!(work, L::DiagonalLinear, h, c)
    map((A, λ) -> prepare_phi_field!(A, λ, h, c), work, L.rates)
end
prepare_phi!(work::AbstractArray{NTuple{4,T}}, L::PairLinear, h, c) where {T} = (work .= pair_block.(c, h, L.a, L.b, L.c, L.d); nothing)
prepare_phi!(work::AbstractArray{NTuple{5,T}}, L::PairLinear, h, c) where {T} = (work .= pair_block.(Ref(Val(5)), c, h, L.a, L.b, L.c, L.d); nothing)

@inline weighted(w, x) = w * x
@inline weighted(w, x::Block) = Block(w*x.a, w*x.b, w*x.c, w*x.d)
@inline plus(x, y) = x + y
@inline plus(x::Block, y::Block) = Block(x.a+y.a, x.b+y.b, x.c+y.c, x.d+y.d)
function collect_phi!(out, work, j, w, first)
    if first
        out .= weighted.(w, getindex.(work, j + 1))
    else
        out .= plus.(out, weighted.(w, getindex.(work, j + 1)))
    end
    return nothing
end
collect_phi!(F::PairFunction, work, j, w, first) = collect_phi!(F.blocks, work, j, w, first)
function collect_phi!(F::DiagonalFunction, work, j, w, first)
    map((A, B) -> (A === nothing || collect_phi!(A, B, j, w, first); nothing), F.arrays, work)
end

# u ← s exp(hL) u, where the phase s is `nothing` when it is one. A field without linear part is multiplied by s alone.
function multiply!(u, F::DiagonalFunction, scratch, s)
    map((x, E) -> (scale!(x, E, s); nothing), components(u), F.arrays)
    return u
end
scale!(x, ::Nothing, ::Nothing) = x
scale!(x, ::Nothing, s) = (x .*= s)
scale!(x, E, ::Nothing) = (x .*= E)
scale!(x, E, s) = (x .*= s .* E)

function multiply!(u, F::PairFunction, scratch, ::Nothing)
    x, y = components(u)
    E = F.blocks
    scratch .= first_row.(E, x, y)
    y .= second_row.(E, x, y)
    copyto!(x, scratch)
    return u
end

# u ← (s exp(hL))⁻¹ u for a rotation
function divide!(u, F::DiagonalFunction, scratch, s)
    map((x, E) -> (scale_back!(x, E, s); nothing), components(u), F.arrays)
    return u
end
scale_back!(x, ::Nothing, ::Nothing) = x
scale_back!(x, ::Nothing, s) = (x .*= conj(s))
scale_back!(x, E, ::Nothing) = (x .*= conj.(E))
scale_back!(x, E, s) = (x .*= conj.(s .* E))

function divide!(u, F::PairFunction, scratch, ::Nothing)
    x, y = components(u)
    E = F.blocks
    scratch .= inverse_first_row.(E, x, y)
    y .= inverse_second_row.(E, x, y)
    copyto!(x, scratch)
    return u
end

# v ← v + a F u
function add_product!(v, a, F::DiagonalFunction, u)
    map((z, E, x) -> (add_term!(z, a, E, F.constant, x); nothing), components(v), F.arrays, components(u))
    return v
end
add_term!(z, a, ::Nothing, constant, x) = (z .+= (a * constant) .* x)
add_term!(z, a, E, constant, x) = (z .+= a .* E .* x)

function add_product!(v, a, F::PairFunction, u)
    (z, w), (x, y) = components(v), components(u)
    E = F.blocks
    z .+= a .* first_row.(E, x, y)
    w .+= a .* second_row.(E, x, y)
    map((r, q) -> (r .+= (a * F.constant) .* q; nothing), other_fields(v), other_fields(u))
    return v
end
other_fields(u) = Base.tail(Base.tail(components(u)))

# v ← v + a L u
function add_linear!(v, a, L::DiagonalLinear, u)
    map((z, λ, x) -> (λ === nothing || (z .+= a .* λ .* x); nothing), components(v), L.rates, components(u))
    return v
end
function add_linear!(v, a, L::PairLinear, u)
    (z, w), (x, y) = components(v), components(u)
    z .+= a .* (L.a .* x .+ L.b .* y)
    w .+= a .* (L.c .* x .+ L.d .* y)
    return v
end

# exp(hL) for one h at a time
mutable struct Rotation{T,F,X}
    exponential::F
    scratch::X
    h::T
end
Rotation(L::LinearPart, u) = (T = real_type(u); Rotation(allocate(L, u, one(T)), scratch_field(L, u), T(NaN)))
scratch_field(::DiagonalLinear, u) = nothing
scratch_field(::PairLinear, u) = similar(first(components(u)))

function rotate!(u, R::Rotation, L::LinearPart, h)
    if h != R.h
        evaluate!(R.exponential, L, h, Exponential(one(h)))
        R.h = h
    end
    return multiply!(u, R.exponential, R.scratch, nothing)
end
