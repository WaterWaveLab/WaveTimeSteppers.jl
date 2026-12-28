# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The order of accuracy, from the coefficients and from computed solutions.

module OrderTests

using Test, WaveTimeSteppers
using WaveTimeSteppers: table, base_method, RungeKuttaMethod

const PAIRS = [LawsonRK43(), LawsonBS32(), LawsonCashKarp54(), LawsonDP54(), LawsonTsit54(), LawsonVerner.(6:9)...]
include("tables.jl")
const EQUAL_STEPS = [LawsonRK4(), LawsonAdamsBashforth(3), LawsonAdamsBashforth(4), ETDRK4(), Krogstad4(), HochbruckOstermann4()]
const VARIANTS = [ModifiedLawson.((LawsonRK4(), LawsonBS32(), LawsonDP54()), (0:2)')..., GeneralizedLawson.((LawsonRK4(), LawsonDP54()), (1:2)')...,
                  OptimizedLawson.((LawsonRK4(), LawsonDP54()))...]

# The conditions of Butcher, one for each rooted tree. For a root that carries the trees t₁, t₂, ... the weight of the
# stages is the product of A times the weights of these trees, and the exact value is 1/γ, with γ the number of
# vertices times the product of the γ of the branches.
function tree_conditions(tab)
    T = eltype(tab.b)
    n = length(tab.b)
    A = [j < i ? tab.rows[i][j] : zero(T) for i in 1:n, j in 1:n]
    weights, orders, densities = [ones(T, n)], [1], [1]
    companion = isempty(tab.defect) ? tab.b : tab.b - tab.defect
    worst, worst_companion = zeros(T, tab.order), zeros(T, tab.order)
    worst[1], worst_companion[1] = abs(sum(tab.b) - 1), abs(sum(companion) - 1)
    function graft(size, left, first, w, density)
        if left == 0
            push!(weights, w), push!(orders, size), push!(densities, size * density)
            exact = 1 / T(size * density)
            worst[size] = max(worst[size], abs(sum(tab.b .* w) - exact))
            worst_companion[size] = max(worst_companion[size], abs(sum(companion .* w) - exact))
            return
        end
        for j in first:length(orders)
            orders[j] > left && break
            graft(size, left - orders[j], j, w .* (A * weights[j]), density * densities[j])
        end
    end
    foreach(size -> graft(size, size - 1, 1, weights[1], 1), 2:tab.order)
    return maximum(abs, tab.c - vec(sum(A; dims = 2))), worst, worst_companion
end

@testset "order conditions of the coefficients, both formulas of every pair" begin
    setprecision(BigFloat, 256) do
        for method in [LawsonRK4(), PAIRS...]
            tab = table(BigFloat, method)
            rows, worst, companion = tree_conditions(tab)
            @test rows < 1e-70
            @test maximum(worst) < 1e-70
            if !isempty(tab.defect)
                @test maximum(companion[1:end-1]) < 1e-70       # the companion has the order below, and no more
                @test companion[end] > 1e-6
            end
        end
    end
end

@testset "a formula of one's own" begin
    wave = SemilinearProblem((rate, ψ, t) -> (rate .= im .* abs2.(ψ) .* ψ .* cos(t)), DiagonalLinear([-2.0im]))
    for method in [LawsonRK4(), PAIRS...]
        tab = table(Float64, method)
        companion = isempty(tab.defect) ? () : tab.b - tab.defect
        own = LawsonRungeKutta(; nodes = tab.c, rows = tab.rows[2:end], weights = tab.b, companion)
        copied = table(Float64, own)
        @test method_order(own) == method_order(method) && copied.error_order == tab.error_order && copied.fsal == tab.fsal
        @test has_error_estimate(own) == has_error_estimate(method)
        u, v = [1.0 + 0.0im], [1.0 + 0.0im]                     # the same formula makes the same steps
        settings = isempty(tab.defect) ? (; step = 0.05) : (; rtol = 1e-7)
        a, b = evolve!(u, wave, 1.0; method, settings...), evolve!(v, wave, 1.0; method = own, settings...)
        @test isapprox(u, v; rtol = 1e-14) && (a.accepted, a.evaluations) == (b.accepted, b.evaluations)
    end
    # The classical formula with the midpoint rule as its companion: the error estimate falls like h³.
    classical = (nodes = (0, 1//2, 1//2, 1), rows = ((1//2,), (0, 1//2), (0, 0, 1)), weights = (1//6, 1//3, 1//3, 1//6))
    wide = LawsonRungeKutta(; classical..., companion = (0, 1, 0, 0))
    @test (method_order(wide), table(Float64, wide).error_order) == (4, 3)
    # A misprint that keeps the sums right lowers the order.
    @test method_order(LawsonRungeKutta(; classical..., rows = ((1//2,), (1//2, 0), (0, 0, 1)))) == 2
    for outer in (m -> GeneralizedLawson(m, 1), m -> ModifiedLawson(m, 1), OptimizedLawson)
        u, v = [1.0 + 0.0im], [1.0 + 0.0im]
        evolve!(u, wave, 1.0; method = outer(LawsonRK4()), step = 0.1)
        evolve!(v, wave, 1.0; method = outer(LawsonRungeKutta(; classical...)), step = 0.1)
        @test isapprox(u, v; rtol = 1e-14)
    end
end

# The equation u′ = λu + u² cos t has a known solution: w = 1/u satisfies w′ = −λw − cos t.
function forced(T, λ)
    a, b = -λ / (1 + λ^2), -1 / (1 + λ^2)                    # w = c exp(−λt) + a cos t + b sin t
    exact(t) = 1 / ((1 - a) * exp(-λ * t) + a * cos(t) + b * sin(t))
    problem = SemilinearProblem((rate, u, t) -> (rate[1] = u[1]^2 * cos(t)), DiagonalLinear([λ]))
    return problem, exact
end
function observed_order(T, method, λ, steps)
    problem, exact = forced(T, λ)
    errors = map(steps) do n
        u = [exact(zero(T))]
        evolve!(u, problem, T(2); method, step = T(2) / n)
        abs(u[1] - exact(T(2)))
    end
    return Float64(log2(errors[1] / errors[2]))
end

@testset "observed order, with and without damping" begin
    λs = (Complex{BigFloat}(-1, 5) / 2, Complex{BigFloat}(0, 3))
    for method in [PAIRS; EQUAL_STEPS; VARIANTS; ETDHeun21(); ETDRK43(); DingKang43(); Krogstad43(); ETDRK54(); ETDRK54FSAL(); ClassicalRK4()], λ in λs
        real(λ) < 0 && method isa RungeKuttaMethod && WaveTimeSteppers.runs_backwards(table(BigFloat, method)) && continue
        p, steps = method_order(method), method isa LawsonAdamsBashforth || method in VARIANTS ? (512, 1024) : (256, 512)
        @test abs(observed_order(BigFloat, method, λ, steps) - p) < 0.25
    end
end

# The force of the wave above turns too fast for a polynomial. Here it is slow, and the methods that learn from the past use
# its slope in every step after the first.
@testset "observed order under a slow force" begin
    slow = SemilinearProblem((r, u, t) -> (r[1] = exp(t / 3)), DiagonalLinear(BigFloat[-1]))
    exact = (3exp(BigFloat(2) / 3) + exp(-BigFloat(2))) / 4
    for method in VARIANTS
        method isa OptimizedLawson && continue                                       # for complex fields only
        errors = map((512, 1024)) do n
            u, learned = BigFloat[1], 0
            s = TimeStepper(slow, u; method)
            for j in 1:n
                step!(u, s, BigFloat(2) / n)
                method isa GeneralizedLawson && (learned += s.kernel.polynomial.used >= 1 && !iszero(s.kernel.polynomial.coefficients[2]))
            end
            method isa GeneralizedLawson && @test learned >= n - 1
            abs(u[1] - exact)
        end
        @test abs(log2(errors[1] / errors[2]) - method_order(method)) < 0.25
    end
end

# For u′ = −2u + u² starting at one, u(t) = 2/(1 + exp(2t)).
# Advance the companion itself by subtracting the defect after every step.
@testset "the two orders of Ding and Kang" begin
    p = SemilinearProblem((r, u, t) -> (r .= u .^ 2), DiagonalLinear(BigFloat[-2]))
    for order in (4, 3)
        errors = map((128, 256)) do n
            u = BigFloat[1]
            s = TimeStepper(p, u; method = DingKang43())
            for j in 1:n
                adaptive_step!(u, s, one(BigFloat)/n; rtol = 1, atol = 1)
                order == 3 && (u .-= s.estimate)
            end
            abs(u[1] - 2/(1 + exp(BigFloat(2))))
        end
        @test abs(log2(errors[1] / errors[2]) - order) < 0.05
    end
end

@testset "the error estimate sees a forcing that depends on time alone" begin
    for method in [PAIRS; ETDRK43(); Krogstad43(); ETDHeun21(); ETDRK54(); ETDRK54FSAL()]
        p = method_order(method)
        # Boole's symmetric weights in ETDRK54 and ETDRK54FSAL integrate degree 5 exactly, so test degree 6 for them.
        deg = method isa Union{ETDRK54,ETDRK54FSAL} ? p + 1 : p
        u = [0.0]
        stepper = TimeStepper(SemilinearProblem((rate, u, t) -> (rate[1] = (deg + 1) * t^deg)), u; method)
        adaptive_step!(u, stepper, 1.0; rtol = 100.0, atol = 100.0)
        @test abs(stepper.estimate[1]) > abs(u[1] - 1) > 1e-7
    end
end

@testset "the two orders of the fifth-order exponential pairs on a coupled system" begin
    # Two coupled modes with non-commuting L and J, checking full orders 5 and 4 for fixed L.
    setprecision(BigFloat, 256) do
        L = PairLinear(BigFloat(-1) / 3, BigFloat(2) / 5, BigFloat(-7) / 10, BigFloat(1) / 4)
        couple!((p, q), (x, y), t) = (p[1] = x[1]^2 - x[1] * y[1] / 2 + cos(t); q[1] = y[1]^2 / 3 + x[1] * y[1] + sin(2t))
        prob = SemilinearProblem(couple!, L)
        start = (BigFloat[1], BigFloat[-1] / 2)
        ref = deepcopy(start)
        evolve!(ref, prob, BigFloat(1) / 2; method = LawsonVerner(6), step = BigFloat(1) / 512)
        for method in (ETDRK54(), ETDRK54FSAL()), order in (5, 4)
            errors = map((64, 128)) do n
                u = deepcopy(start)
                s = TimeStepper(prob, u; method)
                for _ in 1:n
                    adaptive_step!(u, s, BigFloat(1) / (2n); rtol = 100, atol = 100)
                    order == 4 && (u[1] .-= s.estimate[1]; u[2] .-= s.estimate[2])
                end
                max(abs(u[1][1] - ref[1][1]), abs(u[2][1] - ref[2][1]))
            end
            @test abs(Float64(log2(errors[1] / errors[2])) - order) < 0.08
        end
    end
end

@testset "sharp uniform order three of the fifth-order exponential pairs under strong damping" begin
    # u′ = λ u + t²/2 with λ = z/h (z = −1), u(0) = −1/λ³, v′ = u, v(0) = 0; v_n − v(1) = h³ D(z).
    setprecision(BigFloat, 256) do
        for method in (ETDRK54(), ETDRK54FSAL())
            scaled = map((16, 32, 64)) do n
                h = one(BigFloat) / n
                λ = -one(BigFloat) / h
                prob = SemilinearProblem((r, u, t) -> (r[1] = t^2 / 2; r[2] = u[1]), DiagonalLinear([λ, zero(BigFloat)]))
                u = BigFloat[-1 / λ^3, 0]
                evolve!(u, prob, one(BigFloat); method, step = h)
                exact_v = -1 / (6λ) - 1 / (2λ^2) - 1 / λ^3
                Float64(n^3 * (u[2] - exact_v))
            end
            @test abs(scaled[2] - scaled[3]) < 1e-12 && abs(scaled[3]) > 1e-4
        end
    end
end

@testset "ETDRK54 sees every rotating force, while ETDRK54FSAL has exact blind spots" begin
    # First positive root of tan(θ/2) = θ/2 and four whole turns (8π).
    θ₁ = 8.986818915818127
    for θ in (θ₁, 8π)
        wave = SemilinearProblem((r, u, t) -> (r[1] = cis(θ * t)), DiagonalLinear([im * θ]))
        u_fsal, u_clear = ComplexF64[0], ComplexF64[0]
        s_fsal = TimeStepper(wave, u_fsal; method = ETDRK54FSAL())
        s_clear = TimeStepper(wave, u_clear; method = ETDRK54())
        @test adaptive_step!(u_fsal, s_fsal, 1.0; rtol = 1e-10, atol = 1e-10).taken == 1.0
        @test adaptive_step!(u_clear, s_clear, 1.0; rtol = 1000.0, atol = 1000.0).taken == 1.0
        @test abs(s_fsal.estimate[1]) < 1e-13 && abs(u_fsal[1] - cis(θ)) > 0.6
        @test abs(s_clear.estimate[1]) > abs(u_clear[1] - cis(θ)) > 0.6
    end
    # Verify non-vanishing and peak error/estimate bound on rotating angles up to 100.
    worst = 0.0
    for y in (0.0, 1.5, 4π, 8π, 21.5, 50.0, 100.0), x in (-100.0, -25.0, -4π, 0.3, 4π, 8π, 19.0, 100.0)
        wave = SemilinearProblem((r, u, t) -> (r[1] = cis(x * t)), DiagonalLinear([im * y]))
        u = ComplexF64[0]
        s = TimeStepper(wave, u; method = ETDRK54())
        @test adaptive_step!(u, s, 1.0; rtol = 1000.0, atol = 1000.0).taken == 1.0
        exact = cis(x) * phi(1, im * (y - x))
        e, est = abs(u[1] - exact), abs(s.estimate[1])
        @test est > 0
        e > 0.0102 && (worst = max(worst, e / est))
    end
    @test worst < 0.77
end

# Take u′ = iωu + μu with the small damping or detuning μ in N. In a step of length one the samples of N turn like
# f(s) = exp(iωs). The two formulas integrate the parabolas through three of them, and so differ, to first order in μ, by
# μ (1 − c) f[0, 1/2, c, 1] (2φ₃(iω) − φ₂(iω)/2), where c = (1 + √5)/4 is the node of the companion. This vanishes for ω = 0
# only. With c = 3/4 it would vanish for every multiple of 8π.
@testset "the error estimate sees every wave, with $method" for method in (ETDRK43(), Krogstad43())
    c, μ = (1 + sqrt(5)) / 4, 1e-7
    for ω in [0.3; 1:7:99; 4π .* (1:12)]
        f(s) = cis(ω * s)
        divided(x) = length(x) == 1 ? f(x[1]) : (divided(x[2:end]) - divided(x[1:end-1])) / (x[end] - x[1])
        difference = (1 - c) * divided((0, 1/2, c, 1)) * (2phi(3, im * ω) - phi(2, im * ω) / 2)
        u = [1.0 + 0.0im]
        stepper = TimeStepper(SemilinearProblem((rate, u, t) -> (rate[1] = μ * u[1]), DiagonalLinear([im * ω])), u; method)
        adaptive_step!(u, stepper, 1; rtol = 1, atol = 1)
        @test isapprox(stepper.estimate[1], μ * difference; rtol = 1e-4)
    end
end

@testset "two whole turns can hide damping from Ding and Kang" begin
    u = [1.0 + 0.0im]
    wave = SemilinearProblem((rate, u, t) -> (rate[1] = -0.01u[1]), DiagonalLinear([4π * im]))
    s = TimeStepper(wave, u; method = DingKang43())
    @test adaptive_step!(u, s, 1.0; rtol = 1e-6).taken == 1
    @test abs(s.estimate[1]) < 1e-14
    @test abs(u[1] - exp(-0.01)) > 0.009
end

# The first two modes of a Korteweg–de Vries wave. No force acts on the first, so that the fourth stage and the result hold
# its exact value alike. It alone drives the second, whose error the estimate therefore never sees. The exact solution is
# (exp(it), exp(2it)).
@testset "a free mode hides the wave that it drives from Ding and Kang" begin
    modes = SemilinearProblem((r, u, t) -> (r[1] = 0; r[2] = -6im * u[1]^2), DiagonalLinear([1.0im, 8.0im]))
    function follow(method)
        u = [1.0 + 0.0im, 1.0 + 0.0im]
        run = evolve!(u, modes, 5.0; method, rtol = 1e-9)
        return run.rejected, abs(u[2] - cis(10.0))
    end
    rejected, gap = follow(DingKang43())
    @test rejected == 0 && gap > 0.5
    @test last(follow(ETDRK43())) < 1e-8 && last(follow(Krogstad43())) < 1e-8
end

@testset "the error estimate falls like h^k, with k the order of the method" begin
    for method in [PAIRS; ModifiedLawson(LawsonDP54(), 0); OptimizedLawson(LawsonDP54()); ETDHeun21(); ETDRK43(); Krogstad43(); ETDRK54(); ETDRK54FSAL()], λ in (Complex{BigFloat}(-0.5, 2.5), Complex{BigFloat}(0, 3))
        real(λ) < 0 && method isa RungeKuttaMethod && WaveTimeSteppers.runs_backwards(table(BigFloat, method)) && continue
        problem, exact = forced(BigFloat, λ)
        estimates = map((1024, 2048)) do n
            u = [exact(big"0.5")]
            stepper = TimeStepper(problem, u; method, start_time = 0.5)
            adaptive_step!(u, stepper, big"1.0" / n; rtol = 1, atol = 1)
            abs(stepper.estimate[1])
        end
        @test abs(log2(estimates[1] / estimates[2]) - method_order(method)) < 0.25
    end
end

end
