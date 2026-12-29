# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Exponential time differencing: the linear part is exact, and N is replaced over the step by a
# combination of its values at the stages, whose coefficients are functions φ_j(c hL):
#
#     U_i = exp(c_i hL) u + h Σ_j a_ij(hL) N(U_j, t + c_j h).

"""
    ETDHeun21()

The exponential Heun method of order two: `a = exp(hL) u + h φ₁(hL) N(u, t)`, then
`a + h φ₂(hL) (N(a, t + h) − N(u, t))` ([Cox and Matthews (2002)](@cite:Cox2002), Eqs. (20) and (22)).
Two evaluations of `N` in each step. The difference of the two results estimates
the error.

The estimate compares these two values of `N` alone. A wave of rate `−iω` that turns a
whole number of times in the step, `hω = 2πm`, gives the same value twice and hides
its error, without a warning. Give a `max_step` below `π/|ω|` for the fastest wave that matters, or choose
[`ETDRK43`](@ref), which compares four different times.

# Example

The uniform wave of `i ψ_t = 2ψ − |ψ|² ψ`. Half the step divides the error by 2²:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> function gap(h)    # the error at t = 1, where ψ = exp(−i)
           ψ = [1.0 + 0.0im]
           evolve!(ψ, wave, 1.0; method = ETDHeun21(), step = h)
           return abs(ψ[1] - exp(-1im))
       end;

julia> round(gap(0.01) / gap(0.005); digits = 1)
4.0
```
"""
struct ETDHeun21 <: TimeMethod end

"""
    ETDRK4()

The exponential Runge–Kutta method of order four of [Cox and Matthews (2002)](@cite:Cox2002),
Eqs. (26) to (29). Equal steps, four evaluations of `N` in each. It suits strong
damping and strong dispersion (see [Hochbruck and Ostermann (2010)](@cite:Hochbruck2010)).

An undamped wave may grow a little. When a frequency shift `N = iαu` turns it by a
tenth of a radian in each step, `hα = 0.1`, the height grows by up to 1.2 parts in a
million per step, against 102 for [`Krogstad4`](@ref) and none for [`LawsonRK4`](@ref).

# Example

The damped mode `u′ = −1000 (u − cos t) − sin t` follows `cos t`. The step 0.1
is a hundred times longer than the time of the damping:

```jldoctest
julia> using WaveTimeSteppers

julia> force!(rate, u, t) = (rate[1] = 1000cos(t) - sin(t));

julia> balance = SemilinearProblem(force!, DiagonalLinear([-1000.0]));

julia> function gap(method)
           u = [1.0]
           evolve!(u, balance, 1.0; method, step = 0.1)
           return abs(u[1] - cos(1))
       end;

julia> gap(ETDRK4()) < 1e-6, gap(LawsonRK4()) > 1
(true, true)
```
"""
struct ETDRK4 <: TimeMethod end

"""
    ETDRK43()

The method [`ETDRK4`](@ref) of [Cox and Matthews (2002)](@cite:Cox2002) with an error estimate, so that it chooses its steps
from a tolerance: order 4(3), five evaluations of `N` in each step, or four when
the steps are equal. This is the method of [`evolve!`](@ref) for every problem
with a linear part when none is named.

It serves waves of all kinds, slow or fast, free or bound to slower ones, damped or
not. A finer grid can leave the number of evaluations unchanged when the new short
waves stay weak and the linear part outgrows `N` for them, as on the travelling
Korteweg–de Vries train ([Korteweg and de Vries (1895)](@cite:Korteweg1895)). Each evaluation still costs more. A current left in `N`
can also increase the number of evaluations. Seas of free waves cost less with [`LawsonDP54`](@ref),
and more so at tight tolerances. The help of the module says how to choose.

The companion, of order three, has one stage of its own at the time `t + ch`,
where `c = g/2` and `g = (1 + √5)/2` is the golden ratio:

    U₅ = exp(chL) u + h φ₁(chL) (N(U₂, t + h/2) − (1 − c) N(u, t)).

It integrates exactly, with the linear part, the parabola through the values of
`N` at `t`, `t + h/2` and `t + ch`. With a rational `c` a wave could turn a whole
number of times between any two of the stages and so hide its error from the
estimate. With this irrational `c` no frequency does so (compare [Zoto and Bowman (2023)](@cite:Zoto2023) on robust exponential pairs).

A force that turns with a wave faster than the steps is averaged out. A damping of
fast waves written in `N` is such a force. The estimate sees less and less of this
error as the wave turns more often in a step. In a run with a tolerance [`evolve!`](@ref)
then looks for the trace of the force, and warns once if the estimated missed change exceeds twenty tolerances.
The check can miss a force or mistake another force for it. Write what is proportional
to the wave into the linear part, or use [`LawsonDP54`](@ref), which follows the wave.

# Example

A fast harmonic bound to a slower wave: `a′ = −ia` and `b′ = −1000ib + a²`, with
the solution `b = a²/(998i)`. The steps follow the slow wave, not the fast rate:

```jldoctest
julia> using WaveTimeSteppers

julia> rates = DiagonalLinear([-1.0im, -1000.0im]);

julia> bound = SemilinearProblem(rates) do rate, u, t
           rate[1] = 0
           rate[2] = u[1]^2
       end;

julia> start = [1.0 + 0.0im, 1 / 998im];

julia> steps(method) = evolve!(copy(start), bound, 10.0; method).accepted;

julia> steps(ETDRK43()) < steps(LawsonDP54()) / 10
true
```
"""
struct ETDRK43 <: TimeMethod end

"""
    DingKang43()

The method [`ETDRK4`](@ref) of [Cox and Matthews (2002)](@cite:Cox2002) with the third-order companion
of [Ding and Kang (2017)](@cite:Ding2017a), Table 4, p. 8, of order 4(3). The fifth evaluation of `N`
is at the result itself and serves as the first of the next step (as in the endpoint-reusing
strategy of [Whalen et al. (2015)](@cite:Whalen2015), p. 584). Once the run is
under way a step therefore costs four evaluations. On sixteen waves, at the final
relative error 10⁻⁶, this saved 11 to 26 % of the calls to `N` compared with [`ETDRK43`](@ref).

The estimate of the error can be zero for a wrong step (see also [Zoto and Bowman (2023)](@cite:Zoto2023), p. 14). It is
`h (4φ₃ − φ₂)(N₄ − N₅)`, with the functions evaluated at `hL`, and both forces belong to
the end of the step. They are equal when `N` depends on time alone, and also when
it depends only on components that no force acts on. The first harmonic of a weak wave nearly
is such a component, and it drives the second, as in the example. A damping left in `N`
can escape as well when the wave turns quickly. Compare the result with that of another
method before you rely on this pair, for instance [`ETDRK43`](@ref) with a smaller tolerance.

Before the first adaptive trial one extra evaluation compares `N(u, t + h)` with
`N(u, t)` at the same state. A change stops the run. A forcing that starts later or
returns to its first value escapes this check. Equal steps need no estimate and skip the check.

# Example

A free wave `a′ = ia` drives its harmonic, `b′ = 8ib − 6ia²`. The exact solution from `(1, 1)`
is `(exp(it), exp(2it))`. The estimate sees nothing of the error in `b`:

```jldoctest
julia> using WaveTimeSteppers

julia> rates = DiagonalLinear([1.0im, 8.0im]);

julia> waves = SemilinearProblem(rates) do rate, u, t
           rate[1] = 0
           rate[2] = -6im * u[1]^2
       end;

julia> function gap(method)
           u = [1.0 + 0.0im, 1.0 + 0.0im]
           evolve!(u, waves, 5.0; method, rtol = 1e-9)
           return abs(u[2] - exp(10im))
       end;

julia> gap(ETDRK43()) < 1e-8, gap(DingKang43()) > 0.5
(true, true)
```
"""
struct DingKang43 <: TimeMethod end

"""
    Krogstad4()

The method ETDRK4-B of [Krogstad (2005)](@cite:Krogstad2005), Eq. (51), of order four, more
accurate than [`ETDRK4`](@ref) in the examples of that paper. The ranking
depends on the equation: on a simple decay it may be reversed. Equal steps, four
evaluations of `N` in each; [`Krogstad43`](@ref) chooses its steps.

An undamped wave may grow a little: with a frequency shift `N = iαu` and `hα = 0.1`
by up to 102 parts in a million per step, compared with 1.2 for
[`ETDRK4`](@ref).

# Example

The uniform wave of `i ψ_t = 2ψ − |ψ|² ψ`. Half the step divides the error by 2⁴:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> function gap(h)    # the error at t = 1, where ψ = exp(−i)
           ψ = [1.0 + 0.0im]
           evolve!(ψ, wave, 1.0; method = Krogstad4(), step = h)
           return abs(ψ[1] - exp(-1im))
       end;

julia> round(gap(0.1) / gap(0.05); digits = 1)
16.1
```
"""
struct Krogstad4 <: TimeMethod end

"""
    Krogstad43()

The method [`Krogstad4`](@ref) of [Krogstad (2005)](@cite:Krogstad2005) with the companion of [`ETDRK43`](@ref): order
4(3), five evaluations of `N` in each step, or four when the steps are equal. The
two pairs have worst costs within ten per cent on the short tests. On the long
travelling train this pair takes 1.08 to 4.70 times as many calls as [`ETDRK43`](@ref) at the
same tolerance, since short harmonics grow in it until they set its step. It keeps more of its order under strong
damping with a forcing that is not smooth in space.

# Example

The damped mode `u′ = −1000 (u − cos t) − sin t` follows `cos t`. For it this
method takes far fewer steps than [`LawsonDP54`](@ref):

```jldoctest
julia> using WaveTimeSteppers

julia> force!(rate, u, t) = (rate[1] = 1000cos(t) - sin(t));

julia> balance = SemilinearProblem(force!, DiagonalLinear([-1000.0]));

julia> steps(method) = evolve!([1.0], balance, 5.0; method).accepted;

julia> steps(Krogstad43()) < steps(LawsonDP54()) / 30
true
```
"""
struct Krogstad43 <: TimeMethod end

"""
    HochbruckOstermann4()

The five-stage method of [Hochbruck and Ostermann (2005)](@cite:Hochbruck2005), Eq. (5.19), of order
four also when the damping is strong, where [`ETDRK4`](@ref) and
[`Krogstad4`](@ref) may fall to orders two and three (p. 1086; see also [Hochbruck and Ostermann (2010)](@cite:Hochbruck2010)). Equal steps,
five evaluations of `N` in each. An undamped wave may grow nearly as
much as in [`Krogstad4`](@ref).

# Example

The damped mode `u′ = −1000 (u − cos t) − sin t` follows `cos t`. The step 0.1
is a hundred times longer than the time of the damping:

```jldoctest
julia> using WaveTimeSteppers

julia> force!(rate, u, t) = (rate[1] = 1000cos(t) - sin(t));

julia> balance = SemilinearProblem(force!, DiagonalLinear([-1000.0]));

julia> function gap(method)
           u = [1.0]
           evolve!(u, balance, 1.0; method, step = 0.1)
           return abs(u[1] - cos(1))
       end;

julia> gap(HochbruckOstermann4()) < 1e-6
true
```
"""
struct HochbruckOstermann4 <: TimeMethod end

"""
    ETDRK54()

An exponential Runge–Kutta pair of orders five and four with six stages for the
main step on symmetric nodes `(0, 1/4, 1/4, 1/2, 3/4, 1)` and a seventh stage at
half the golden ratio, `c₇ = (1 + √5)/4`, used by the error estimate alone. Seven
evaluations of `N` per adaptive step, and six when the steps are equal.

The main weights obey reflection symmetry `exp(−z) bⱼ(z) = bⱼ′(−z)` (compare [Celledoni et al. (2008)](@cite:Celledoni2008), Eq. (8), p. 306), so an
isolated undamped harmonic carries no first-order numerical growth, and reduce at
`z = 0` to the classical six-stage fifth-order weights `(7, 0, 32, 12, 32, 7)/90` ([Butcher (1964)](@cite:Butcher1964)). For a
fixed linear operator `L` the pair achieves full orders five and four on coupled
systems; under strong damping that grows as the step shrinks, its uniform order
is three (compare the stiff stage barrier of [Luan and Ostermann (2014)](@cite:Luan2014), Theorem 5.1).

The error estimate compares the force at the irrational node `c₇` with the cubic
interpolant through `(0, 1/4, 1/2, 1)` and never vanishes for any single rotating
force `exp(iνt)` (`ν ≠ 0`) at any real linear phase angle (compare [Zoto and Bowman (2023)](@cite:Zoto2023) on robust exponential pairs). Because its leading
multiplier tends to six rather than zero at high frequencies, it remains sensitive
to fast damping left in `N`, though superposed forces (such as a cosine at an
independent frequency) can still cancel. At tight tolerances (`10⁻⁶` and below) it
often needs fewer calls than [`ETDRK43`](@ref), at the price of higher storage and
more calls at loose tolerances.

# Example

The forced mode `u′ = 3i u + u² cos(t)` from `u(0) = 1`. Halving the step divides
the error by 2⁵:

```jldoctest
julia> using WaveTimeSteppers

julia> wave = SemilinearProblem((r, u, t) -> (r[1] = u[1]^2 * cos(t)), DiagonalLinear([3.0im]));

julia> exact = inv((1 - 3im / 8) * exp(-6im) + (3im * cos(2) + sin(2)) / 8);

julia> function gap(h)
           u = ComplexF64[1]
           evolve!(u, wave, 2.0; method = ETDRK54(), step = h)
           return abs(u[1] - exact)
       end;

julia> round(gap(0.05) / gap(0.025); digits = 0)
32.0
```
"""
struct ETDRK54 <: TimeMethod end

"""
    ETDRK54FSAL()

The same six-stage fifth-order exponential step as [`ETDRK54`](@ref), paired with
a fourth-order companion whose seventh stage is the accepted step itself. Once a
run is under way its force opens the next step (first same as last), so both
adaptive and equal steps cost six evaluations of `N`. Without a linear part the
weights `(7, 0, 32, 12, 32, 7, 0)/90` and `(3, 0, 16, 4, 16, 0, 3)/42` belong to
the family of [Balac (2013)](@cite:Balac2013a) (see also [Papakostas and Papageorgiou (1996)](@cite:Papakostas1996)).

Unlike [`DingKang43`](@ref), the estimate sees generic time-dependent forcing,
but it has exact blind spots on modes whose linear angle `θ = |ωh|` satisfies
`tan(θ/2) = θ/2` (`θ ≈ 8.99, 15.45, 21.81, …`), where any purely time-dependent
force is invisible, and at multiples of four whole turns (`θ = 8πm`), where every
stage samples the same phase. On sixteen benchmark waves at final error `10⁻⁶`
this saves roughly a fifth of the calls of [`ETDRK54`](@ref). Check the result
against [`ETDRK54`](@ref) or [`ETDRK43`](@ref) before relying on it.

# Example

Adaptive integration of a damped forced mode `u′ = −u + cos(t)`:

```jldoctest
julia> using WaveTimeSteppers

julia> forced = SemilinearProblem((r, u, t) -> (r[1] = cos(t)), DiagonalLinear([-1.0]));

julia> u = [1.0];

julia> evolve!(u, forced, 2.0; method = ETDRK54FSAL(), rtol = 1e-9);

julia> exact = (cos(2) + sin(2) + exp(-2)) / 2;

julia> abs(u[1] - exact) < 1e-8
true
```
"""
struct ETDRK54FSAL <: TimeMethod end

const ExponentialMethod = Union{ETDHeun21,ETDRK4,ETDRK43,DingKang43,Krogstad4,Krogstad43,HochbruckOstermann4,ETDRK54,ETDRK54FSAL}
phi_depth(::ExponentialMethod) = Val(4)
phi_depth(::Union{ETDRK54,ETDRK54FSAL}) = Val(5)

# The numbers a + b g with a and b rational and g = (1 + √5)/2, the golden ratio, for which g² = g + 1. The tables keep
# them exact until the precision of the state is known.
struct Golden <: Number
    a::Rational{Int}
    b::Rational{Int}
end
const GOLDEN = Golden(0, 1)
Base.promote_rule(::Type{Golden}, ::Type{<:Union{Integer,Rational}}) = Golden
Base.convert(::Type{Golden}, x::Union{Integer,Rational}) = Golden(x, 0)
Base.:+(x::Golden, y::Golden) = Golden(x.a + y.a, x.b + y.b)
Base.:-(x::Golden, y::Golden) = Golden(x.a - y.a, x.b - y.b)
Base.:*(x::Golden, y::Golden) = Golden(x.a * y.a + x.b * y.b, x.a * y.b + x.b * y.a + x.b * y.b)
Base.iszero(x::Golden) = iszero(x.a) && iszero(x.b)
Base.isless(x::Golden, y::Golden) = Float64(x) < Float64(y)
(::Type{T})(x::Golden) where {T<:AbstractFloat} = T(x.a) + T(x.b) * (1 + sqrt(T(5))) / 2

# A coefficient Σ w φ_j(c hL), written as in the papers with φ(j, c), sums and factors.
struct PhiSum
    terms::Vector{Tuple{Golden,Int,Golden}}                   # (w, j, c), without repetition
    function PhiSum(terms)
        kept = Dict{Tuple{Int,Golden},Golden}()
        for (w, j, c) in terms
            kept[(j, c)] = get(kept, (j, c), Golden(0, 0)) + w
        end
        return new(sort!([(w, j, c) for ((j, c), w) in kept if !iszero(w)]; by = x -> (x[2], x[3])))
    end
end
φ(j, c = 1) = PhiSum([(Golden(1, 0), j, convert(Golden, c))])
Base.:(==)(a::PhiSum, b::PhiSum) = a.terms == b.terms
Base.:+(a::PhiSum, b::PhiSum) = PhiSum([a.terms; b.terms])
Base.:*(w::Union{Integer,Rational,Golden}, a::PhiSum) = PhiSum([(w * v, j, c) for (v, j, c) in a.terms])
Base.:-(a::PhiSum) = -1 * a
Base.:-(a::PhiSum, b::PhiSum) = a + -b

value_at_zero(::Type{T}, a::PhiSum) where {T} = sum(T(w) / factorial(j) for (w, j, _) in a.terms)

# Each row lists the stages that it uses with their coefficients. The companion, when there is one, has
# weights of its own, and its difference from the method estimates the error.
function table(::ETDHeun21)
    return (order = 2, c = (0, 1), rows = ((), (1 => φ(1),)),
            b = (1 => φ(1) - φ(2), 2 => φ(2)), companion = (1 => φ(1),))
end

function table(::ETDRK4)
    # Cox and Matthews (2002), Eqs. (26)–(29), p. 436, where (e^{z/2} − 1)²/z = φ₁(z) − φ₁(z/2).
    a = φ(1, HALF)
    return (order = 4, c = (0, HALF, HALF, 1), rows = ((), (1 => HALF * a,), (2 => HALF * a,), (1 => φ(1) - a, 3 => a)),
            b = fourth_order_weights(2, 3), companion = ())
end

function table(::Krogstad4)
    # Krogstad (2005), Eq. (51), p. 80. The functions of stage i have the argument c_i hL.
    a, b = φ(1, HALF), φ(2, HALF)
    return (order = 4, c = (0, HALF, HALF, 1),
            rows = ((), (1 => HALF * a,), (1 => HALF * a - b, 2 => b), (1 => φ(1) - 2φ(2), 3 => 2φ(2))),
            b = fourth_order_weights(2, 3), companion = ())
end

# Ding and Kang (2017), Table 4. Row five advances the solution. Only
# the companion moves the fourth weight to the force at the endpoint.
function table(::DingKang43)
    tab = table(ETDRK4())
    companion = (Base.front(tab.b)..., 5 => last(tab.b).second)
    return (; tab..., c = (tab.c..., 1), rows = (tab.rows..., tab.b), companion)
end

table(::ETDRK43) = with_companion(table(ETDRK4()))
table(::Krogstad43) = with_companion(table(Krogstad4()))
# One more stage at the time c = g/2 of the step, where g is the golden ratio. The weights integrate exactly the parabola
# through the values at 0, 1/2 and c, and the row of the stage gives the companion its order three.
function with_companion(tab)
    g = GOLDEN
    c = 1 // 2 * g
    return (; tab..., c = (tab.c..., c), rows = (tab.rows..., (1 => (c - 1) * φ(1, c), 2 => φ(1, c))),
            companion = (1 => φ(1) - 2g * φ(2) + 8(g - 1) * φ(3), 2 => 2g * g * φ(2) - 8g * φ(3), 5 => 8φ(3) - 2φ(2)))
end

fourth_order_weights(i, j) =
    (1 => φ(1) - 3φ(2) + 4φ(3), i => 2φ(2) - 4φ(3), j => 2φ(2) - 4φ(3), 4 => 4φ(3) - φ(2))

function table(::HochbruckOstermann4)
    # Hochbruck and Ostermann (2005), Eq. (5.19), p. 1087.
    a, b = φ(1, HALF), φ(2, HALF)
    a₅₂ = HALF * b - φ(3) + 1 // 4 * φ(2) - HALF * φ(3, HALF)
    a₅₄ = 1 // 4 * b - a₅₂
    return (order = 4, c = (0, HALF, HALF, 1, HALF),
            rows = ((), (1 => HALF * a,), (1 => HALF * a - b, 2 => b), (1 => φ(1) - 2φ(2), 2 => φ(2), 3 => φ(2)),
                    (1 => HALF * a - 2a₅₂ - a₅₄, 2 => a₅₂, 3 => a₅₂, 4 => a₅₄)),
            b = (1 => φ(1) - 3φ(2) + 4φ(3), 4 => 4φ(3) - φ(2), 5 => 4φ(2) - 8φ(3)), companion = ())
end

# Shared six-stage fifth-order exponential step on symmetric nodes (0, 1/4, 1/4, 1/2, 3/4, 1).
function etdrk5_core()
    a, b = φ(1, 1 // 4), φ(2, 1 // 4)
    d, e = φ(1, HALF), φ(2, HALF)
    f, g = φ(1, 3 // 4), φ(2, 3 // 4)
    p, q, r, s = φ(1), φ(2), φ(3), φ(4)
    row2 = (1 => 1 // 4 * a,)
    row3 = (1 => 1 // 4 * (a - b), 2 => 1 // 4 * b)
    row4 = (1 => HALF * d - e, 2 => -1 * e, 3 => 2 * e)
    row5 = (1 => 3 // 4 * f - 9 // 8 * g, 4 => 9 // 8 * g)
    row6 = (1 => -3 // 7 * p - 8 // 7 * f + 16 // 7 * g,
            2 => -HALF * p + 25 // 21 * f - 17 // 21 * g,
            3 => 37 // 14 * p - 2 * q + 23 // 21 * f - 43 // 21 * g,
            4 => -8 // 7 * (f + g),
            5 => -5 // 7 * p + 2 * q + 12 // 7 * g)
    w₁ = p - 19 // 3 * q + 64 // 3 * r - 32 * s
    w₃ = 8 * q - 112 // 3 * r + 64 * s
    w₅ = -8 // 3 * q + 80 // 3 * r - 64 * s
    w₆ = q - 32 // 3 * r + 32 * s
    x = 2 // 15 * (q - 2 * r)
    return (rows = ((), row2, row3, row4, row5, row6), w = (w₁, w₃, w₅, w₆), x = x)
end

function table(::ETDRK54)
    core = etdrk5_core()
    w₁, w₃, w₅, w₆ = core.w
    x = core.x
    main = (1 => w₁ + x, 3 => w₃ - 4 * x, 4 => 6 * x, 5 => w₅ - 4 * x, 6 => w₆ + x)
    root = 2 * GOLDEN - 1
    late = HALF * GOLDEN
    v = φ(2, late)
    row7 = (1 => late * φ(1, late) + (-1 + 4 // 7 * root - 2 * late) * v,
            2 => (-7 // 2 + 13 // 14 * root) * v,
            3 => (5 - 11 // 7 * root) * v,
            4 => 4 // 7 * root * v)
    L = (5 // 2 - root, 0, -4 + 4 // 3 * root, 5 // 2 - HALF * root, 0, 1 // 6 * root)
    Δ = (1, 0, -4, 6, -4, 1)
    W = 3 * φ(3) - φ(2)
    H = 6 * φ(1, 0) + 120 * W
    V = 48 * W
    companion = ((j => w + L[j] * H + Δ[j] * V for (j, w) in main)..., 7 => -1 * H)
    return (order = 5, c = (0, 1 // 4, 1 // 4, HALF, 3 // 4, 1, late),
            rows = (core.rows..., row7), b = main, companion)
end

function table(::ETDRK54FSAL)
    core = etdrk5_core()
    w₁, w₃, w₅, w₆ = core.w
    x = core.x
    weights(j, y) = (1 => w₁ + y, 3 => w₃ - 4 * y, 4 => 6 * y, 5 => w₅ - 4 * y, j => w₆ + y)
    main = weights(6, x)
    companion = weights(7, 5 // 7 * x)
    return (order = 5, c = (0, 1 // 4, 1 // 4, HALF, 3 // 4, 1, 1),
            rows = (core.rows..., main), b = main, companion)
end

function defect(tab)
    isempty(tab.companion) && return ()
    weight(row, j) = reduce(+, [a for (i, a) in row if i == j]; init = 0 * φ(1))
    return Tuple(j => weight(tab.b, j) - weight(tab.companion, j) for j in eachindex(tab.c))
end

# Factored defects for the two 5(4) pairs avoid finite-precision cancellation on constant and smooth forces
# and reduce stored operator arrays.
struct Clear54Defect{T,F}
    W::F
    L₃::T
    L₄::T
    L₆::T
end
struct FSAL54Defect
    ix::Int
    iy::Int
end
defect_row(::ExponentialMethod, tab) = defect(tab)
defect_row(::Union{ETDRK54,ETDRK54FSAL}, tab) = ()
make_defect(::ExponentialMethod, L, u, ::Type{T}, index!) where {T} = nothing
function make_defect(::ETDRK54, L, u, ::Type{T}, index!) where {T}
    root = 2 * GOLDEN - 1
    return Clear54Defect(allocate(L, u, zero(T)), T(-4 + 4 // 3 * root), T(5 // 2 - HALF * root), T(1 // 6 * root))
end
function make_defect(::ETDRK54FSAL, L, u, ::Type{T}, index!) where {T}
    core = etdrk5_core()
    w₆, x = core.w[4], core.x
    return FSAL54Defect(index!(2 // 7 * x), index!(w₆ + 5 // 7 * x))
end

mutable struct ExponentialStages{T,S,F,X,B,G,D}
    const order::Int
    const c::Vector{T}
    const rows::Vector{Vector{Tuple{Int,Int}}}   # for each stage, then b and the defect: (stage, function)
    const sums::Vector{Vector{Tuple{F,Int,T,Bool}}}
    const work::B
    const functions::Vector{F}
    const exponents::Vector{T}
    const exponentials::Vector{F}
    const which::Vector{Int}
    const rates::Vector{S}
    const stage::S
    const first::S
    const scratch::X
    const needed::Int                      # the stages after this one serve the error estimate alone
    const endpoint::Bool                   # the last stage gives the result
    const reject_time::Bool                # stop if N depends explicitly on time (DingKang43 only)
    const extra_defect::D                  # factored defect for ETDRK54 / ETDRK54FSAL, or nothing
    checked::Bool                          # compared the force at two times
    ready::Bool                            # this trial evaluated the endpoint
    known::Bool
    h::T
    const fastest::T                       # the largest |Im λ|
    const inverse_miss::G                  # what `missed_change` needs for the step `missed_h`
    missed_h::T
    alike::Int                             # the last accepted steps of the same length `counted_h`, when it was looked for
    counted_h::T
    warned::Bool
end

function make_kernel(method::ExponentialMethod, L::LinearPart, u)
    T = real_type(u)
    tab = table(method)
    kept = PhiSum[]
    index(a) = something(findfirst(==(a), kept), length(kept) + 1)
    index!(a) = (i = index(a); i > length(kept) && push!(kept, a); i)
    rows = [Tuple{Int,Int}[(j, index!(a)) for (j, a) in row if !isempty(a.terms)] for row in (tab.rows..., tab.b, defect_row(method, tab))]
    extra = make_defect(method, L, u, T, index!)
    c = T[tab.c...]
    exponents, which = distinct([c; one(T)])
    values = T[value_at_zero(T, a) for a in kept]
    functions = [allocate(L, u, x) for x in values]
    exponentials = [allocate(L, u, one(c)) for c in exponents]
    # Group each contribution by the argument of φ. The first one starts a new sum.
    sums = [[(E, 0, one(T), true)] for E in exponentials]
    for (F, a) in zip(functions, kept)
        start = true
        for (i, node) in pairs(exponents), (w, j, t) in a.terms
            T(t) == node || continue
            push!(sums[i], (F, j, T(w), start))
            start = false
        end
    end
    return ExponentialStages(tab.order, c, rows, sums, phi_storage(first(exponentials), phi_depth(method)), functions, exponents, exponentials,
        which, [new_state(u) for _ in c], new_state(u), new_state(u), scratch_field(L, u), maximum(first, tab.b),
        method isa Union{DingKang43,ETDRK54FSAL}, method isa DingKang43, extra, false, false, false, T(NaN),
        fastest(L, T), method isa Union{ETDRK43,Krogstad43} ? allocate(L, u, zero(T)) : nothing, T(NaN), 0, T(NaN), false)
end

method_order(k::ExponentialStages) = k.order
error_order(k::ExponentialStages) = isempty(last(k.rows)) && k.extra_defect === nothing ? 0 : k.order

prepare_defect!(::Union{Nothing,FSAL54Defect}, L, h) = nothing
prepare_defect!(d::Clear54Defect, L, h) = (evaluate!(d.W, L, h, DefectW()); nothing)

function prepare!(k::ExponentialStages, L, h)
    h == k.h && return k
    for (c, terms) in zip(k.exponents, k.sums)
        prepare_phi!(k.work, L, h, c)
        for (F, j, w, start) in terms
            collect_phi!(F, k.work, j, w, start)
        end
    end
    prepare_defect!(k.extra_defect, L, h)
    k.h = h
    return k
end

evaluate_rate!(rate, k::ExponentialStages, p, u, t) = (p.nonlinear!(rate, u, t); rate)

function evaluate_defect!(err, k::ExponentialStages, ::Nothing, h)
    zero_state!(err)
    n = length(k.c)
    for (j, a) in k.rows[n+2]
        add_product!(err, h, k.functions[a], k.rates[j])
    end
    return err
end

function evaluate_defect!(err, k::ExponentialStages, d::Clear54Defect, h)
    r = k.rates
    L₃, L₄, L₆ = d.L₃, d.L₄, d.L₆
    # A = (N₇ − N₁) − L₃(N₃ − N₁) − L₄(N₄ − N₁) − L₆(N₆ − N₁),
    # ΔN = (N₁ − 2N₃ + N₄) − 2(N₃ − 2N₄ + N₅) + (N₄ − 2N₅ + N₆),
    # D = 6h A + h W(hL) (120 A − 48 ΔN).
    each_field(err, k.stage, r[1], r[3], r[4], r[5], r[6], r[7]) do e, s, n₁, n₃, n₄, n₅, n₆, n₇
        @. e = (n₇ - n₁) - L₃ * (n₃ - n₁) - L₄ * (n₄ - n₁) - L₆ * (n₆ - n₁)
        @. s = 120 * e - 48 * (((n₁ - n₃) - (n₃ - n₄)) - 2 * ((n₃ - n₄) - (n₄ - n₅)) + ((n₄ - n₅) - (n₅ - n₆)))
        @. e *= 6 * h
        return nothing
    end
    return add_product!(err, h, d.W, k.stage)
end

function evaluate_defect!(err, k::ExponentialStages, d::FSAL54Defect, h)
    r = k.rates
    zero_state!(err)
    each_field(k.stage, r[1], r[3], r[4], r[5], r[6]) do s, n₁, n₃, n₄, n₅, n₆
        @. s = ((n₁ - n₃) - (n₃ - n₄)) - 2 * ((n₃ - n₄) - (n₄ - n₅)) + ((n₄ - n₅) - (n₅ - n₆))
        return nothing
    end
    add_product!(err, h, k.functions[d.ix], k.stage)
    each_field(k.stage, r[6], r[7]) do s, n₆, n₇
        @. s = n₆ - n₇
        return nothing
    end
    return add_product!(err, h, k.functions[d.iy], k.stage)
end

function trial!(out, err, k::ExponentialStages, p::SemilinearProblem, u, t, h, keep::Bool)
    prepare!(k, p.linear, h)
    start_rate!(k, p, u, t.first, keep)
    if k.reject_time && err !== nothing && !k.checked
        later = evaluate_rate!(last(k.rates), k, p, u, t.last)
        same_state(first(k.rates), later) || throw(ArgumentError(
            "DingKang43() found that N changes with time at the same state. Its error estimate compares " *
            "forces at a single time and can miss this change. Use ETDRK43() instead."))
        k.checked = true
    end
    n = length(k.c)
    for i in 2:(err === nothing ? k.needed : n)
        exponential_row!(k.stage, k, u, h, i)
        evaluate_rate!(k.rates[i], k, p, k.stage, stage_time(t, k.c[i], h))
    end
    k.ready = k.endpoint && err !== nothing
    if k.ready
        copy_state!(out, k.stage)
    else
        exponential_row!(out, k, u, h, n + 1)
    end
    err === nothing || evaluate_defect!(err, k, k.extra_defect, h)
    return out
end

function exponential_row!(out, k, u, h, i)
    copy_state!(out, u)
    e = k.which[i]
    e == 0 || multiply!(out, k.exponentials[e], k.scratch, nothing)
    for (j, a) in k.rows[i]
        add_product!(out, h, k.functions[a], k.rates[j])
    end
    return out
end

function accept!(k::ExponentialStages, L, u, v, H, reusable)
    k.alike = 0                            # `heed!` counts a step that was looked at
    k.known = reusable && k.ready          # a fixed or relaxed step can lack the endpoint force
    k.known && copy_state!(k.first, last(k.rates))
    return nothing
end
forget!(k::ExponentialStages) = (k.known = false; nothing)

# What the estimate cannot see ---------------------------------------------------------------------------
#
# The weights of these methods average out a force that turns with a wave faster than the step, such as a damping
# written in N, and so do those of their companions. The values of the force still betray it. The two pairs of order
# four know them at the times 0, 1/2 (twice), 1 and c = g/2 of the step. A slow force puts the value at c on the
# parabola through the others. A miss r is read as the trace of a force B e^{λs} beside the parabola, so that
# B = r/D(z) with z = hλ, where D(z) is the miss of e^{zs} itself. No undamped wave but the one at rest makes D
# vanish, since g is irrational. Such a force changes the wave by h e^z B in the step. The estimate sees at least seven
# tenths of the error of an undamped wave up to one turn in the step, and beyond a share that falls with small rebounds,
# so that only faster waves are looked at.
# Five values cannot tell every force from every other. A force that turns against the wave does little to it and leaves
# the same trace, and the two together can cancel their traces.

struct InverseMiss{T}                      # 1/D(z) for the waves that turn more than once in the step, and zero for the others
    c::T
end
@inline (f::InverseMiss)(z::Real) = zero(z)
@inline (f::InverseMiss)(z) = abs(imag(z)) > 2 * oftype(f.c, π) ? inv(off_parabola(one(z), exp(z / 2), exp(z), exp(f.c * z), f.c)) : zero(z)
# The miss of the value `late` at the time c from the parabola through the values at 0, 1/2 and 1.
@inline off_parabola(start, middle, stop, late, c) = late - (1 - c) * (1 - 2c) * start - 4c * (1 - c) * middle - c * (2c - 1) * stop

@inline function pair_block(f::InverseMiss, h, a, b, c, d)
    a, b, c, d = h*a, h*b, h*c, h*d
    x, δ = (a + d) / 2, (a - d) / 2
    r = sqrt(complex(δ * δ + b * c))
    p, q = f(x + r), f(x - r)
    odd = iszero(r) ? slope(f, x, p) : (p - q) / 2r
    return assemble((; δ, b, c), of_kind(δ, (p + q) / 2), of_kind(δ, odd))
end
# The derivative of p = 1/D(z), for two equal rates.
@inline slope(f, z, p) = iszero(p) ? p : -p^2 * off_parabola(zero(z), exp(z / 2) / 2, exp(z), f.c * exp(f.c * z), f.c)
@inline of_kind(::Real, x) = real(x)
@inline of_kind(::Complex, x) = x

fastest(L::DiagonalLinear, ::Type{T}) where {T} =
    maximum(λ -> λ === nothing ? zero(T) : T(maximum(abs ∘ imag, λ)), L.rates)
fastest(L::PairLinear, ::Type{T}) where {T} = T(maximum(pair_frequency.(L.a, L.b, L.c, L.d)))
@inline function pair_frequency(a, b, c, d)
    x, r = (a + d) / 2, sqrt(complex(((a - d) / 2)^2 + b * c))
    return max(abs(imag(x + r)), abs(imag(x - r)))
end

# The largest change that the accepted step from u to v may have missed, relative to the tolerance.
function missed_change(k::ExponentialStages{T}, L, u, v, h, atol, rtol) where {T}
    G, half = k.inverse_miss, k.exponentials[k.which[2]]
    turns_fast(k, h) || return zero(rtol)
    if h != k.missed_h
        evaluate!(G, L, h, InverseMiss(last(k.c)))
        k.missed_h = h
    end
    n₁, n₂, n₃, n₄, n₅ = k.rates
    return sqrt(missed_square(G, half, map(components, (n₁, n₂, n₃, n₄, n₅)), components(u), components(v), h, last(k.c), atol, rtol))
end
turns_fast(k::ExponentialStages{T}, h) where {T} = k.inverse_miss !== nothing && abs(h) * k.fastest > 2 * T(π)
missed_square(G::DiagonalFunction, half, N, u, v, h, c, atol, rtol) =
    reduce(max, map((g, E, x, y, floor, n::Vararg{Any,5}) -> g === nothing ? zero(rtol) : largest(missed_by_wave, g, E, n..., x, y, h, c, floor, rtol),
                    G.arrays, half.arrays, u, v, atol, N...))
missed_square(G::PairFunction, half, N, u, v, h, c, atol, rtol) =
    largest(missed_by_pair, G.blocks, half.blocks, map(first, N)..., map(second, N)..., u[1], u[2], v[1], v[2], h, c, atol[1], atol[2], rtol)
@inline second(x) = x[2]

@inline function missed_by_wave(g, E, n₁, n₂, n₃, n₄, n₅, x, y, h, c, floor, rtol)
    r = off_parabola(n₁, (n₂ + n₃) / 2, n₄, n₅, c)
    B = g * r
    half = E * B
    whole = E * half
    return believed(r, n₂ - n₃, n₁ - n₂ - n₃ + n₄, B - 2half + whole) ? relative_square(h * whole, x, y, floor, rtol) : zero(rtol)
end
@inline function missed_by_pair(G, E, n₁, n₂, n₃, n₄, n₅, m₁, m₂, m₃, m₄, m₅, x₁, x₂, y₁, y₂, h, c, floor₁, floor₂, rtol)
    r, s = off_parabola(n₁, (n₂ + n₃) / 2, n₄, n₅, c), off_parabola(m₁, (m₂ + m₃) / 2, m₄, m₅, c)
    B, C = first_row(G, r, s), second_row(G, r, s)
    half, half₂ = first_row(E, B, C), second_row(E, B, C)
    whole, whole₂ = first_row(E, half, half₂), second_row(E, half, half₂)
    yes = believed(r, n₂ - n₃, n₁ - n₂ - n₃ + n₄, B - 2half + whole) || believed(s, m₂ - m₃, m₁ - m₂ - m₃ + m₄, C - 2half₂ + whole₂)
    return yes ? max(relative_square(h * whole, x₁, y₁, floor₁, rtol), relative_square(h * whole₂, x₂, y₂, floor₂, rtol)) : zero(rtol)
end
# A slow force misses the parabola as well. When the stages know it badly, the two middle values differ. When it varies
# fast, the second difference of its values is large. A miss is therefore a trace when it exceeds √2 times the difference
# of the middle values, and 1/√50 of the second difference as well. A smaller one than the latter still counts when the
# turning force that it stands for makes up the second difference to within 2 %.
@inline believed(r, scatter, bend, turning) =
    abs2(r) > 2abs2(scatter) && (abs2(r) > abs2(bend) / 50 || abs2(bend - turning) < abs2(bend) / 2500)
