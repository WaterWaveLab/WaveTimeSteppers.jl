# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    TimeMethod

The abstract type of time-stepping methods before [`Relaxation`](@ref).
To accept a method wrapped in [`Relaxation`](@ref) as
well, use `Union{TimeMethod, Relaxation}`. A Runge–Kutta formula of your own becomes
such a method with [`LawsonRungeKutta`](@ref).

```jldoctest
julia> using WaveTimeSteppers

julia> fourth_order(m::TimeMethod) = method_order(m) == 4;

julia> fourth_order(LawsonRK4())
true
```
"""
abstract type TimeMethod end
abstract type RungeKuttaMethod <: TimeMethod end

"""
    LawsonRK4()

The classical Runge–Kutta method of order four with the linear part integrated
exactly ([Lawson (1967)](@cite:Lawson1967)), also known as the integrating factor method. Equal
steps, four evaluations of `N` in each, using Kutta's four-stage tableau ([Hairer et al. (1993)](@cite:Hairer1993a), Table 1.2, p. 138). An undamped wave with a frequency shift
`N = iαu` never grows in it while `|hα| ⩽ 2√2`. This single mode gives no guarantee for a long train.

# Example

The uniform wave of `i ψ_t = 2ψ − |ψ|² ψ`. Half the step divides the error by 2⁴:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> function gap(h)    # the error at t = 1, where ψ = exp(−i)
           ψ = [1.0 + 0.0im]
           evolve!(ψ, wave, 1.0; method = LawsonRK4(), step = h)
           return abs(ψ[1] - exp(-1im))
       end;

julia> round(gap(0.1) / gap(0.05); digits = 1)
15.9
```
"""
struct LawsonRK4 <: RungeKuttaMethod end

"""
    LawsonRK43()

The method [`LawsonRK4`](@ref) with an error estimate: order 4(3), five
evaluations of `N` in each trial, or four with `step = h` ([Lawson (1967)](@cite:Lawson1967)). The companion
is the third-order formula of Ralston, as given by [Bogacki and Shampine (1989)](@cite:Bogacki1989),
Eq. (2.6), which shares the first two stages.

# Example

The uniform wave of `i ψ_t = 2ψ − |ψ|² ψ`, with the steps chosen by a tolerance:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> ψ = [1.0 + 0.0im];

julia> evolve!(ψ, wave, 1.0; method = LawsonRK43(), rtol = 1e-10);

julia> isapprox(ψ[1], exp(-1im); atol = 1e-9)
true
```
"""
struct LawsonRK43 <: RungeKuttaMethod end

"""
    LawsonBS32()

The pair of [Bogacki and Shampine (1989)](@cite:Bogacki1989), order 3(2), built on the third-order
formula of Ralston, with the linear part integrated exactly following [Lawson (1967)](@cite:Lawson1967). The first trial needs four evaluations and further
trials three when the starting rate can be reused. It suits loose tolerances.

# Example

Ten steps cost 31 evaluations of `N`, the first one included:

```jldoctest
julia> using WaveTimeSteppers

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u .^ 2));

julia> run = evolve!([1.0], decay, 1; method = LawsonBS32(), step = 0.1);

julia> run.evaluations
31
```
"""
struct LawsonBS32 <: RungeKuttaMethod end

"""
    LawsonCashKarp54()

The pair of [Cash and Karp (1990)](@cite:Cash1990), Eq. (5), order 5(4), six evaluations, with the linear
part integrated exactly following [Lawson (1967)](@cite:Lawson1967). Its last stage lies before the previous one in time,
so no linear mode may decay in the direction of the step.

# Example

The uniform wave of `i ψ_t = 2ψ − |ψ|² ψ`. Half the step divides the error by 2⁵:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> function gap(h)    # the error at t = 1, where ψ = exp(−i)
           ψ = [1.0 + 0.0im]
           evolve!(ψ, wave, 1.0; method = LawsonCashKarp54(), step = h)
           return abs(ψ[1] - exp(-1im))
       end;

julia> round(gap(0.1) / gap(0.05); digits = 1)
32.0
```
"""
struct LawsonCashKarp54 <: RungeKuttaMethod end

"""
    LawsonDP54()

The pair of [Dormand and Prince (1980)](@cite:Dormand1980), Table 2, order 5(4), with the linear part
integrated exactly following [Lawson (1967)](@cite:Lawson1967). The first trial needs seven evaluations of `N` and each
further trial six when the starting rate can be reused. This is the method of [`evolve!`](@ref) for a problem
without linear part, and the first to try for free waves, damped or not.
On a sea with independent phases it needs about a third of the evaluations of [`ETDRK43`](@ref)
for the same error. For three weak waves in resonance, the analysis of [Yang et al. (2021)](@cite:Yang2021c), Eq. (27),
proves that every such method keeps the slow exchange exact, even when a step is long for the waves.

The method works in the frame that turns, and decays, with each linear wave. Its
steps become short when a wave follows a slower forcing instead, as a strongly
damped mode does, or a fast harmonic bound to a longer wave. In a periodic train
of the Korteweg–de Vries equation ([Korteweg and de Vries (1895)](@cite:Korteweg1895)) all harmonics are bound. In the travelling
train tested, the number of evaluations grew roughly as the square of the
number of grid points. There [`ETDRK43`](@ref) needs far fewer evaluations.

# Example

Two waves of one envelope, `i a_t = (|a|² + 2|b|²) a` and `i b_t = b + (|b|² + 2|a|²) b`,
keep their amplitudes and turn at the frequencies 1.5 and 3.25:

```jldoctest
julia> using WaveTimeSteppers

julia> waves = SemilinearProblem(DiagonalLinear([0, -im])) do rate, u, t
           a, b = u
           rate[1] = -im * (abs2(a) + 2abs2(b)) * a
           rate[2] = -im * (abs2(b) + 2abs2(a)) * b
       end;

julia> u = [1.0 + 0.0im, 0.5 + 0.0im];

julia> run = evolve!(u, waves, 10.0; method = LawsonDP54(), rtol = 1e-9);

julia> isapprox(u, [exp(-15im), 0.5exp(-32.5im)]; atol = 1e-7)
true
```
"""
struct LawsonDP54 <: RungeKuttaMethod end

"""
    LawsonTsit54()

The pair of [Tsitouras (2011)](@cite:Tsitouras2011), Table 1, order 5(4), with the linear part integrated
exactly following [Lawson (1967)](@cite:Lawson1967). The first trial needs seven evaluations and further trials six when the starting rate can be reused.
Its coefficients are computed to 84 digits from the order conditions, since
the published ones are rounded to sixteen.

# Example

Ten steps cost 61 evaluations of `N`, the first one included:

```jldoctest
julia> using WaveTimeSteppers

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u .^ 2));

julia> run = evolve!([1.0], decay, 1; method = LawsonTsit54(), step = 0.1);

julia> run.evaluations
61
```
"""
struct LawsonTsit54 <: RungeKuttaMethod end

"""
    LawsonVerner(order)

The pairs of [Verner (1978)](@cite:Verner1978), Tables 5 to 8, of order 6(5), 7(6), 8(7) and 9(8), with the linear
part integrated exactly following [Lawson (1967)](@cite:Lawson1967): 8, 10, 13 and 16 evaluations of `N` in each step, one
fewer with `step = h`. The orders 7, 8 and 9 have stages that go back
in time, so no linear mode may decay in the direction of the step. Order 9
also evaluates `N` beyond the end of each step, at the time `t + 4h/3`, and so a
little after the final time of a run.

# Example

The uniform wave of `i ψ_t = 2ψ − |ψ|² ψ`, to eleven digits in ten steps:

```jldoctest
julia> using WaveTimeSteppers

julia> cubic!(rate, ψ, t) = (rate .= im .* abs2.(ψ) .* ψ);

julia> wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]));

julia> function gap(h)    # the error at t = 1, where ψ = exp(−i)
           ψ = [1.0 + 0.0im]
           evolve!(ψ, wave, 1.0; method = LawsonVerner(8), step = h)
           return abs(ψ[1] - exp(-1im))
       end;

julia> gap(0.1) < 1e-11
true
```
"""
struct LawsonVerner <: RungeKuttaMethod
    order::Int
    function LawsonVerner(order::Integer)
        order in 6:9 || throw(ArgumentError("the order of LawsonVerner is 6, 7, 8 or 9 (got $order)"))
        return new(order)
    end
end

"""
    ClassicalRK4()

The classical Runge–Kutta method of order four applied to the whole right-hand
side `L u + N(u, t)`, for comparison. Its tableau is Kutta's classical four-stage
scheme ([Hairer et al. (1993)](@cite:Hairer1993a), Table 1.2, p. 138), and for the
linear wave `u′ = iωu`, stability requires `|hω| ⩽ 2√2`.

# Example

A wave of frequency 40 with the step 0.1, for which `h|ω| = 4`:

```jldoctest
julia> using WaveTimeSteppers

julia> zero!(rate, u, t) = fill!(rate, 0);

julia> wave = SemilinearProblem(zero!, DiagonalLinear([-40.0im]));

julia> function amplitude(method)
           u = [1.0 + 0.0im]
           evolve!(u, wave, 10.0; method, step = 0.1)
           return abs(u[1])
       end;

julia> amplitude(LawsonRK4()) ≈ 1, amplitude(ClassicalRK4()) > 1e80
(true, true)
```
"""
struct ClassicalRK4 <: RungeKuttaMethod end

"""
    LawsonRungeKutta(; nodes, rows, weights, companion = ())

Your own explicit Runge–Kutta formula, with the linear part integrated exactly as in
[`LawsonRK4`](@ref) ([Lawson (1967)](@cite:Lawson1967)). Copy its table as a book prints it: the `nodes`, which are the
fractions of the step at which the stages stand, the `rows` of coefficients of every
stage but the first, and the `weights` of the result. The weights of a second result, the
`companion`, provide the error estimate that a tolerance needs. Fractions such as
`1//3` serve every precision.

The orders of both results are computed from the table with the rooted-tree conditions
of Butcher ([Hairer et al. (1993)](@cite:Hairer1993a), Theorem 2.13, p. 153), so
that a misprint shows as a lower [`method_order`](@ref). The formula can enter
[`ModifiedLawson`](@ref), [`GeneralizedLawson`](@ref), [`OptimizedLawson`](@ref) and
[`Relaxation`](@ref) like the others.

# Example

The method of Heun, with that of Euler as its companion:

```jldoctest
julia> using WaveTimeSteppers

julia> heun = LawsonRungeKutta(nodes = (0, 1), rows = ((1,),),
                               weights = (1//2, 1//2), companion = (1, 0));

julia> method_order(heun), has_error_estimate(heun)
(2, true)

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u .^ 2));

julia> u = [1.0];

julia> evolve!(u, decay, 1.0; method = heun, rtol = 1e-8);

julia> isapprox(u[1], 0.5; rtol = 1e-6)    # the solution is 1/(1 + t)
true
```
"""
struct LawsonRungeKutta{C,A,B,D} <: RungeKuttaMethod
    nodes::C
    rows::A
    weights::B
    companion::D
    order::Int
    error_order::Int
    function LawsonRungeKutta(; nodes, rows, weights, companion = ())
        c, A, b, d = Tuple(nodes), Tuple(Tuple.(rows)), Tuple(weights), Tuple(companion)
        all(x -> x isa Real && isfinite(x), (c..., Iterators.flatten(A)..., b..., d...)) ||
            throw(ArgumentError("the coefficients of a formula are finite real numbers"))
        n = length(c)
        n > 0 && iszero(c[1]) || throw(ArgumentError("the first stage is the state itself, so the first node is 0"))
        length.(A) == ntuple(identity, n - 1) || throw(ArgumentError(
            "$n nodes need $(n - 1) rows, one for each stage after the first, and the row of stage i has i − 1 numbers " *
            "(got rows of the lengths $(length.(A)))"))
        length(b) == n && length(d) in (0, n) || throw(ArgumentError(
            "give one weight for each of the $n stages (got $(length(b)), and $(length(d)) in the companion)"))
        for i in 2:n
            isapprox(sum(Float64, A[i-1]), c[i]; atol = 1e-10) || throw(ArgumentError(
                "the coefficients of stage $i add up to $(sum(Float64, A[i-1])) and its node is $(c[i]); look for a misprint"))
        end
        order, second = order_of(A, b), isempty(d) ? 0 : order_of(A, d)
        order > 0 && (isempty(d) || second > 0) || throw(ArgumentError(
            "the weights of a result add up to 1 (got $(sum(Float64, b))" *
            (isempty(d) ? "" : ", and $(sum(Float64, d)) in the companion") * "); look for a misprint"))
        d == b && throw(ArgumentError("the companion repeats the weights, so that the error estimate would be zero"))
        return new{typeof(c),typeof(A),typeof(b),typeof(d)}(c, A, b, d, order, isempty(d) ? order : min(order, second) + 1)
    end
end

# The order that the weights b reach with the rows A, from the conditions of Butcher, one for each rooted tree. For a
# root that carries the trees t₁, t₂, ... the weight wᵢ of stage i is the product of (A w(t₁))ᵢ, (A w(t₂))ᵢ, ..., and
# the sum Σ bᵢwᵢ has to be 1/γ, with γ the number of vertices times the product of the γ of the branches.
function order_of(rows, weights)
    n = length(weights)
    A, b = [j < i ? Float64(rows[i-1][j]) : 0.0 for i in 1:n, j in 1:n], Float64[weights...]
    trees = [(; vertices = 1, w = ones(n), γ = 1)]
    meets(tree) = abs(dot(b, tree.w) - 1 / tree.γ) <= 1e-10
    function graft!(found, vertices, left, first, w, γ)
        left == 0 && return push!(found, (; vertices, w, γ = vertices * γ))
        for j in first:length(trees)
            trees[j].vertices > left && break
            graft!(found, vertices, left - trees[j].vertices, j, w .* (A * trees[j].w), γ * trees[j].γ)
        end
        return found
    end
    meets(trees[1]) || return 0
    for vertices in 2:n                    # an explicit formula of n stages has at most the order n
        found = graft!(empty(trees), vertices, vertices - 1, 1, ones(n), 1)
        all(meets, found) || return vertices - 1
        append!(trees, found)
    end
    return n
end

# Coefficients -------------------------------------------------------------------------------------------
#
# The stages are U_i = u + h Σ_{j<i} rows[i][j] N_j at the times c_i h, the result is u + h Σ b_j N_j, and
# the error estimate is h Σ defect_j N_j, the weights b minus those of the companion. When the last stage
# is the result itself (`fsal`), its evaluation is the first one of the next step.

struct RungeKuttaTable{T}
    order::Int
    error_order::Int                       # the power of h in the error estimate
    c::Vector{T}
    rows::Vector{Vector{T}}
    b::Vector{T}
    defect::Vector{T}
    fsal::Bool
end

function table_of(::Type{T}, order, c, rows, b, companion = (); fsal = false, error_order = order) where {T}
    defect = isempty(companion) ? T[] : T[b...] - T[companion...]
    return RungeKuttaTable{T}(order, error_order, T[c...], [T[row...] for row in ((), rows...)], T[b...], defect, fsal)
end

runs_backwards(table::RungeKuttaTable) = !issorted(table.c) || last(table.c) > 1

const HALF = 1 // 2

function table(T, ::Union{ClassicalRK4,LawsonRK4})
    return table_of(T, 4, (0, HALF, HALF, 1), ((HALF,), (0, HALF), (0, 0, 1)), (1//6, 1//3, 1//3, 1//6))
end

function table(T, m::LawsonRungeKutta)
    fsal = length(m.nodes) > 1 && last(m.nodes) == 1 && (last(m.rows)..., 0) == m.weights
    return table_of(T, m.order, m.nodes, m.rows, m.weights, m.companion; fsal, m.error_order)
end

function table(T, ::LawsonRK43)
    # A companion of order three on the times 0, h/2 and h alone would have the weights of Simpson, as the
    # method itself, and its estimate would miss a forcing that depends on time only. This one has a stage
    # at 3h/4.
    return table_of(T, 4, (0, HALF, HALF, 3//4, 1), ((HALF,), (0, HALF), (0, 3//4, 0), (0, 0, 1, 0)),
                    (1//6, 1//3, 1//3, 0, 1//6), (2//9, 1//3, 0, 4//9, 0))
end

function table(T, ::LawsonBS32)
    # Ralston's formula in Bogacki and Shampine (1989), Eq. (2.6), p. 322, and the second-order weights of p. 324.
    b = (2//9, 1//3, 4//9)
    return table_of(T, 3, (0, HALF, 3//4, 1), ((HALF,), (0, 3//4), b), (b..., 0),
                    (7//24, 1//4, 1//3, 1//8); fsal = true)
end

function table(T, ::LawsonCashKarp54)
    # Cash and Karp (1990), Eq. (5), p. 206.
    rows = ((1//5,), (3//40, 9//40), (3//10, -9//10, 6//5), (-11//54, 5//2, -70//27, 35//27),
            (1631//55296, 175//512, 575//13824, 44275//110592, 253//4096))
    return table_of(T, 5, (0, 1//5, 3//10, 3//5, 1, 7//8), rows,
                    (37//378, 0, 250//621, 125//594, 0, 512//1771),
                    (2825//27648, 0, 18575//48384, 13525//55296, 277//14336, 1//4))
end

function table(T, ::LawsonDP54)
    # Dormand and Prince (1980), Table 2, p. 23.
    b = (35//384, 0, 500//1113, 125//192, -2187//6784, 11//84)
    rows = ((1//5,), (3//40, 9//40), (44//45, -56//15, 32//9),
            (19372//6561, -25360//2187, 64448//6561, -212//729),
            (9017//3168, -355//33, 46732//5247, 49//176, -5103//18656), b)
    return table_of(T, 5, (0, 1//5, 3//10, 4//5, 8//9, 1, 1), rows, (b..., 0),
                    (5179//57600, 0, 7571//16695, 393//640, -92097//339200, 187//2100, 1//40); fsal = true)
end

function table(T, ::LawsonTsit54)
    # Tsitouras (2011), Table 1, p. 772. The further digits solve the order conditions and condition (2) of
    # pp. 771–772 with c₂, c₃, c₄, b₂ and the last weight of the companion kept; the row sums give the first
    # column. The column headed b̂ holds the differences b − b̂ up to the sixth, and the last weight of the
    # companion is 1/66: read as weights, the printed numbers would not even sum to one.
    digits(xs...) = map(x -> parse(T, x), xs)
    c₅ = parse(T, "0.980025540904509685729810286287024595494213797956302476885476429322119595076108030260")
    c = T[0, 161//1000, 327//1000, 9//10, c₅, 1, 1]
    tails = ((),
        digits("0.335480655492356988544426874250230774675121177393430391537369234245294192976164141157"),
        digits("-6.35944848997507484314815991238382562595270064741562670330592885020728872123521024437",
               "4.36229543286958141101772731819088686102781335971376021299106215675226492609770716508"),
        digits("-11.7488835640628278777471703397857729618874417825986289928866692800902061566359378159",
               "7.49553934288983620830460478456435815565867916151818672101013281621364879344055204975",
               "-0.0924950663617552492565020793320719161134998340602953524403475045293046905641138953964"),
        digits("-12.9209693178471092917061186817833593954178075195574345916631225043992851926834318445",
               "8.15936789857615864318040079453925348518191832113505330574835542395500922264867373499",
               "-0.0715849732814009972245305425258297386912721314736354488272113965954637240230377787884",
               "-0.0282690503940683829090030572127122414671763362687977000761787620127676457129157914221"),
        digits("0.01",
               "0.479889650414499574775249532290596519913040462199033248833263494425454206015307452351",
               "1.37900857410374189319227482185687277075646264309136052593494006739724569802756129333",
               "-3.29006951543608067990104758571136385011568329089493615853129679959481381104992540168",
               "2.32471052409977398241535591839876579610906023322296241194406004631446539105471602784"))
    rows = ntuple(i -> (c[i+1] - sum(tails[i]; init = zero(T)), tails[i]...), 6)
    differences = digits("0.000816434459656746903223636063354686240186253759015904761094060467077044752746391312730",
                         "-0.00788087801026199601031472767252630423862873377710312860325812960495295914264974363036",
                         "0.144711007173262907537165147972635116720922712343167677619514233896760819649499853570",
                         "-0.582357165452555225019937610652042179426078123956738779767304543880369403895023388975",
                         "0.458082105929186946661636518832554297442804727978839817947468443473207062088948447752")
    defect = T[0, differences..., -1//66]
    defect[1] = -sum(@view defect[2:end])
    tsitouras = table_of(T, 5, c, rows, (rows[end]..., 0); fsal = true)
    return RungeKuttaTable{T}(5, 5, c, tsitouras.rows, tsitouras.b, defect, true)
end

function table(T, method::LawsonVerner)
    # Verner (1978), Tables 5 to 8, pp. 786–789: b is the row of higher order, the barred row its companion.
    method.order == 6 && return verner6(T)
    method.order == 7 && return verner7(T)
    method.order == 8 && return verner8(T)
    return verner9(T)
end

function verner6(T)
    # The sixth stage of the table (c = 1) and the seventh (c = 8/9) do not use each other and are
    # exchanged here, so that no stage goes back in time.
    rows = ((1//18,), (-1//12, 1//4), (-2//81, 4//27, 8//81), (40//33, -4//11, -56//11, 54//11),
            (-8716//891, 656//297, 39520//891, -416//11, 52//27),
            (-369//73, 72//73, 5380//219, -12285//584, 2695//1752, 0),
            (3015//256, -9//4, -4219//78, 5985//128, -539//384, 693//3328, 0))
    return table_of(T, 6, (0, 1//18, 1//6, 2//9, 2//3, 8//9, 1, 1), rows,
                    (57//640, 0, -16//65, 1377//2240, 121//320, 891//8320, 0, 2//35),
                    (3//80, 0, 4//25, 243//1120, 77//160, 0, 73//700, 0))
end

function verner7(T)
    rows = ((1//12,), (0, 1//6), (1//16, 0, 3//16), (21//16, 0, -81//16, 9//2),
            (1344688//250563, 0, -1709184//83521, 1365632//83521, -78208//250563),
            (-559//384, 0, 6, -204//47, 14//39, -4913//78208),
            (-625//224, 0, 12, -456//47, 48//91, 14739//136864, 6//7),
            (-12253//99144, 0, 16//27, 16//459, 29072//161109, -2023//75816, 112//12393, 0),
            (30517//2512, 0, -7296//157, 268728//7379, 2472//2041, -3522621//10743824, 132//157, 0, -12393//4396))
    return table_of(T, 7, (0, 1//12, 1//6, 1//4, 3//4, 16//17, 1//2, 1, 2//3, 1), rows,
                    (2881//40320, 0, 0, 1216//2961, -2624//4095, 24137569//57482880, -4//21, 0, 4131//3920, -157//1260),
                    (7//90, 0, 0, 16//45, 16//45, 0, 2//15, 7//90, 0, 0))
end

function verner8(T)
    rows = ((1//4,), (5//72, 1//72), (1//32, 0, 3//32), (106//125, 0, -408//125, 352//125),
            (1//48, 0, 0, 8//33, 125//528), (-1263//2401, 0, 0, 39936//26411, -64125//26411, 5520//2401),
            (37//392, 0, 0, 0, 1625//9408, -2//15, 61//6720),
            (17176//25515, 0, 0, -47104//25515, 1325//504, -41792//25515, 20237//145800, 4312//6075),
            (-23834//180075, 0, 0, -77824//1980825, -636635//633864, 254048//300125, -183//7000, 8//11, -324//3773),
            (12733//7600, 0, 0, -20032//5225, 456485//80256, -42599//7125, 339227//912000, -1029//4180, 1701//1408, 5145//2432),
            (-27061//204120, 0, 0, 40448//280665, -1353775//1197504, 17662//25515, -71687//1166400, 98//225, 1//16, 3773//11664, 0),
            (11203//8680, 0, 0, -38144//11935, 2354425//458304, -84046//16275, 673309//1636800, 4704//8525, 9477//10912, -1029//992, 0, 729//341))
    return table_of(T, 8, (0, 1//4, 1//12, 1//8, 2//5, 1//2, 6//7, 1//7, 2//3, 2//7, 1, 1//3, 1), rows,
                    (31//720, 0, 0, 0, 0, 16//75, 16807//79200, 16807//79200, 243//1760, 0, 0, 243//1760, 31//720),
                    (13//288, 0, 0, 0, 0, 32//125, 31213//144000, 2401//12375, 1701//14080, 2401//19200, 19//450, 0, 0))
end

function verner9(T)
    # The table abbreviates (a + b√6)/d by the pair a, b over d.
    r = sqrt(T(6))
    v(a, b, d) = (a + b * r) / d
    c = (0, 1//12, 1//9, 1//6, v(2, 2, 15), v(6, 1, 15), v(6, -1, 15), 2//3, 1//2, 1//3, 1//4, 4//3, 5//6, 1, 1//6, 1)
    rows = ((1//12,), (1//27, 2//27), (1//24, 0, 1//8), (v(4, 94, 375), 0, v(-94, -84, 125), v(328, 208, 375)),
            (v(9, -1, 150), 0, 0, v(312, 32, 1425), v(69, 29, 570)),
            (v(927, -347, 1250), 0, 0, v(-16248, 7328, 9375), v(-489, 179, 3750), v(14268, -5798, 9375)),
            (2//27, 0, 0, 0, 0, v(16, -1, 54), v(16, 1, 54)),
            (19//256, 0, 0, 0, 0, v(118, -23, 512), v(118, 23, 512), -9//256),
            (11//144, 0, 0, 0, 0, v(266, -1, 864), v(266, 1, 864), -1//16, -8//27),
            (v(5034, -271, 61440), 0, 0, 0, 0, 0, v(7859, -1626, 10240), v(-2232, 813, 20480), v(-594, 271, 960), v(657, -813, 5120)),
            (v(5996, -3794, 405), 0, 0, 0, 0, v(-4342, -338, 9), v(154922, -40458, 135), v(-4176, 3794, 45),
             v(-340864, 242816, 405), v(26304, -15176, 45), -26624//81),
            (v(3793, 2168, 103680), 0, 0, 0, 0, v(4042, 2263, 13824), v(-231278, 40717, 69120), v(7947, -2168, 11520),
             v(1048, -542, 405), v(-1383, 542, 720), 2624//1053, 3//1664),
            (-137//1296, 0, 0, 0, 0, v(5642, -337, 864), v(5642, 337, 864), -299//48, 184//81, -44//9, -5120//1053, -11//468, 16//9),
            (v(33617, -2168, 518400), 0, 0, 0, 0, v(-3846, 31, 13824), v(155338, -52807, 345600), v(-12537, 2168, 57600),
             v(92, 542, 2025), v(-1797, -542, 3600), 320//567, -1//1920, 4//105, 0),
            (v(-36487, -30352, 279600), 0, 0, 0, 0, v(-29666, -4499, 7456), v(2779182, -615973, 186400), v(-94329, 91056, 93200),
             v(-232192, 121408, 17475), v(101226, -22764, 5825), -169984//9087, -87//30290, 492//1165, 0, 1260//233))
    return table_of(T, 9, c, rows,
                    (23//525, 0, 0, 0, 0, 0, 0, 171//1400, 86//525, 93//280, -2048//6825, -3//18200, 39//175, 0, 9//25, 233//4200),
                    (103//1680, 0, 0, 0, 0, 0, 0, -27//140, 76//105, -201//280, 1024//1365, 3//7280, 12//35, 9//280, 0, 0))
end
