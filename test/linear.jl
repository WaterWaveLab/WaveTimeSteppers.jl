# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Linear waves are exact for steps of any length, and impossible requests are refused with a clear message.

module LinearTests

using Test, WaveTimeSteppers

const LAWSON = [LawsonRK4(), LawsonRK43(), LawsonBS32(), LawsonDP54(), LawsonTsit54(), LawsonVerner(6)]
const BACKWARD = [LawsonCashKarp54(), LawsonVerner(7), LawsonVerner(8), LawsonVerner(9)]
const VARIANTS = [ModifiedLawson(LawsonDP54(), 0), GeneralizedLawson(LawsonDP54(), 2)]
const OTHERS = [ETDHeun21(), ETDRK4(), ETDRK43(), DingKang43(), Krogstad4(), Krogstad43(), HochbruckOstermann4(), ETDRK54(), ETDRK54FSAL(), LawsonAdamsBashforth(3), LawsonAdamsBashforth(4)]
nothing!(rate, u, t) = foreach(x -> fill!(x, 0), components(rate))
largest(u) = maximum(x -> maximum(abs, x), components(u))
difference(u, v) = maximum(map((x, y) -> maximum(abs, x .- y), components(u), components(v)))

@testset "water waves over the depth d, the mean flow included" begin
    g, d = 9.81, 2.0
    k = [0.0, 0.3, 1.0, 5.0, 40.0]
    K = @. k * tanh(k * d)
    ω = @. sqrt(g * K)
    η, ψ = complex.([0.1, 0.2, 0.1, 0.05, 0.01], [0.0, 0.1, -0.1, 0.02, 0.01]), complex.([0.3, 0.1, 0.4, 0.02, 0.01], [0.0, 0.3, 0.2, 0.05, 0.0])
    function exact(t)
        s = [iszero(w) ? t : sin(w * t) / w for w in ω]
        return (@.(η * cos(ω * t) + K * ψ * s), @.(ψ * cos(ω * t) - g * η * s))
    end
    problem = SemilinearProblem(nothing!, PairLinear(0, K, -g, 0))
    for method in [LAWSON; BACKWARD; VARIANTS; OTHERS], h in (0.7, -0.7)
        u = (copy(η), copy(ψ))
        stepper = TimeStepper(problem, u; method)
        for _ in 1:5
            step!(u, stepper, h)
        end
        @test difference(u, exact(5h)) < 1e-13
    end
end

@testset "damping of every strength, and fields without linear part" begin
    λ = [0.0, -1e-3 - 1.0im, -2.0 + 30.0im, -1e3 + 0.0im, -1e7 + 5.0im]
    problem = SemilinearProblem(nothing!, DiagonalLinear(λ, nothing, -0.5))
    for method in [LAWSON; VARIANTS; OTHERS]
        u = (ones(ComplexF64, 5), [1.0, 2.0], [4.0f0])
        stepper = TimeStepper(problem, (u[1], u[2], [4.0]); method)
        v = (u[1], u[2], [4.0])
        for _ in 1:4
            step!(v, stepper, 0.5)
        end
        @test maximum(abs, v[1] .- exp.(2 .* λ)) < 1e-14
        @test v[2] == [1.0, 2.0]
        @test v[3] ≈ [4exp(-1.0)] rtol = 1e-15
    end
    for method in BACKWARD
        u = (ones(ComplexF64, 5), [1.0, 2.0], [4.0])
        @test_throws "go back in time" evolve!(u, problem, 1.0; method)
    end
end

@testset "rounding errors in the past are not amplified" begin
    # Without nonlinear term the step is exp(hL) u, whatever the past seems to say.
    for q in 1:2, z in (0.5im, 1.5im, 9.5im, -0.9 + 0.0im, -50.0 + 0.0im)
        u = [1.0 + 0.0im]
        stepper = TimeStepper(SemilinearProblem(nothing!, DiagonalLinear([4z])), u; method = ModifiedLawson(LawsonDP54(), q))
        step!(u, stepper, 0.25)
        stepper.kernel.polynomial.older .= 1e-3
        previous = copy(u)
        step!(u, stepper, 0.25)
        @test u ≈ exp(z) .* previous rtol = 1e-14
    end
end

# On u′ = (λ + μ)u, subtracting N at the start of the step adds hμ g(hλ) u to it, where g is what the quadrature misses.
missed(method, z) = (tab = WaveTimeSteppers.table(Float64, method); phi(1, z) - sum(b * exp((1 - c) * z) for (b, c) in zip(tab.b, tab.c)))

@testset "a fast wave is not fed by the polynomial" begin
    for (y, c) in (1 => 2e-6, 3 => 7e-4, 10 => 0.4)                     # the numbers of the documentation
        @test maximum(abs(missed(LawsonDP54(), im * s)) for s in 0:0.01:y) ≈ c rtol = 0.12
    end
    turns = [0.3, 0.99, 1.01, 3.0, 6.0, 10.0, 30.0, 1000.0]             # radians in a step
    h, ν = 0.2, 1.0
    for q in 0:2, method in (ModifiedLawson(LawsonDP54(), q), GeneralizedLawson(LawsonDP54(), max(q, 1)))
        u = ones(ComplexF64, length(turns))
        evolve!(u, SemilinearProblem((rate, u, t) -> (rate .= im * ν .* u), DiagonalLinear(im .* turns ./ h)), 200.0; method, step = h)
        @test all(x -> abs(abs(x) - 1) < 0.01, u)                       # without the rule, more than 10²⁰
    end
    # The polynomial still serves in the damped waves, turning or not: a constant forcing is then integrated exactly.
    λ = [-1e3, -50.0 + 40.0im, -0.1 + 4.0im]
    for method in (ModifiedLawson(LawsonDP54(), 0), GeneralizedLawson(LawsonDP54(), 2))
        u = zeros(ComplexF64, 3)
        evolve!(u, SemilinearProblem((rate, u, t) -> fill!(rate, 1), DiagonalLinear(λ)), 2.0; method, step = 0.2)
        @test u ≈ @. (exp(2λ) - 1) / λ
    end
end

@testset "where the polynomial serves" begin
    # In turn a wave near its forced state −N/λ, a free wave, a forced wave too fast for the step, a wave at its forced
    # state but with a forcing that turns with it, and two waves damped by e¹⁰⁰ in a step, under a forcing that changes
    # slowly and under one that decays by e⁵. The state acts on none of the forcings.
    λ = [2.0im, 2.0im, 20.0im, 2.0im, -1e3 + 0.0im, -1e3 + 0.0im]
    forcing(t) = [1.0 + 0.2t, 0.1, 1.0, cis(2t), 1.0 + 0.2t, exp(-50t)]
    start = [0.5im, 1.0, 0.05im, 0.5im, 1.0, 1.0]
    problem = SemilinearProblem((rate, u, t) -> (rate .= forcing(t)), DiagonalLinear(λ))
    # The same on the real and imaginary parts, for which L is a pair.
    parts = SemilinearProblem((rate, u, t) -> (rate[1] .= real.(forcing(t)); rate[2] .= imag.(forcing(t))),
                              PairLinear(real.(λ), -imag.(λ), imag.(λ), real.(λ)))
    for (method, q) in (ModifiedLawson(LawsonDP54(), 1) => 1, GeneralizedLawson(LawsonDP54(), 1) => 1, GeneralizedLawson() => 2)
        u = complex.(start)
        v = (real.(u), imag.(u))
        a, b = TimeStepper(problem, u; method), TimeStepper(parts, v; method)
        foreach(_ -> (step!(u, a, 0.1); step!(v, b, 0.1)), 1:4)
        value, slope = a.kernel.polynomial.coefficients
        @test value ≈ [forcing(0.3)[1], 0, 0, 0, forcing(0.3)[5], 0]
        method isa GeneralizedLawson && @test slope ≈ [0.2, 0, 0, 0, 0.2, 0] atol = 1e-12
        for i in 1:q+1
            @test complex.(b.kernel.polynomial.coefficients[i]...) ≈ a.kernel.polynomial.coefficients[i] atol = 1e-10
        end
    end
    # The units of the fields do not matter, however small their numbers.
    for size in (1f-30, 1f0, 1f30), method in (GeneralizedLawson(), ModifiedLawson(LawsonDP54(), 2))
        jump = SemilinearProblem((rate, u, t) -> (rate[1] = size * (t < 5e-8) - u[1]))
        u = [0f0]
        stepper = TimeStepper(jump, u; method)
        step!(u, stepper, 1f-7)
        step!(u, stepper, 1f0)
        @test 0 <= u[1] / size < 1f-7
    end
end

@testset "the polynomial does not shorten the step of the plain method" begin
    polynomials = [ModifiedLawson.(Ref(LawsonDP54()), 0:2); GeneralizedLawson.(Ref(LawsonDP54()), 1:2)]
    steps(method, wave, u, T) = (run = evolve!(copy(u), wave, T; method); run.accepted + run.rejected)
    # A decaying shape r^k carried by a uniform current: the shortest waves are strongly damped, and the current turns
    # them by up to K radians in a unit of time.
    function carried(K)
        k, shape = collect(0.0:K), complex(0.8 .^ (0:K))
        return SemilinearProblem((n, u, t) -> (n .= .-im .* k .* u .+ 0.05 .* k .^ 2 .* shape .* cis.(-t .* k)), DiagonalLinear(-0.05 .* k .^ 2)), shape
    end
    for method in polynomials
        @test steps(method, carried(400)..., 5.0) == steps(method, carried(100)..., 5.0) < steps(LawsonDP54(), carried(100)..., 5.0)
    end
    # A wave that N damps decays as with the method alone, however strong the linear damping is.
    for (z, w) in ((-0.999, -3.75), (-1.0, -3.75), (-5.0, -3.0), (-1000.0, -10.0)), method in polynomials
        wave = SemilinearProblem((n, u, t) -> (n .= w .* u), DiagonalLinear([z]))
        ends = map(m -> only(evolve!([1.0], wave, 100; method = m, step = 1, saveat = [100]).samples)[1], (LawsonDP54(), method))
        @test abs(ends[2]) <= 1.001 * abs(ends[1])
    end
    # Without a linear part there is nothing to gain, and the result is that of the method alone.
    for method in polynomials
        a, b = [1.5, 0.0], [1.5, 0.0]
        duffing = SemilinearProblem((n, u, t) -> (n[1] = u[2]; n[2] = -u[1] - 2u[1]^3))
        evolve!(a, duffing, 5.0; method)
        evolve!(b, duffing, 5.0; method = LawsonDP54())
        @test a == b
    end
end

@testset "a free wave and its harmonic exchange energy as with the plain method" begin
    # x′ = i(ωx + γ x̄y) and y′ = i(2ωy + γ x²) conserve |x|² + |y|². The forcing of each wave turns with the wave.
    ω, γ = 0.3, 0.08
    exchange(ω) = SemilinearProblem((n, u, t) -> (n[1] = im * γ * conj(u[1]) * u[2]; n[2] = im * γ * u[1]^2), DiagonalLinear(im .* [ω, 2ω]))
    start, T = [sqrt(0.96) + 0.0im, -0.2 + 0.0im], 5000.0
    exact = copy(start)
    evolve!(exact, exchange(0.0), T; method = LawsonVerner(8), step = 0.25)
    exact .*= cis.([ω, 2ω] .* T)
    errors = map((LawsonDP54(), GeneralizedLawson(), ModifiedLawson(LawsonDP54(), 2))) do method
        u = copy(start)
        evolve!(u, exchange(ω), T; method, step = 1.0)
        maximum(abs, u - exact)
    end
    @test maximum(errors) < 1.2 * errors[1] < 0.01
end

@testset "a conservative wave does not grow" begin
    # The gain of log|u| in a step for u′ = i(ω + ν)u, with |ν| ⩽ 1 and any ω. The method alone gives at most 1.4 × 10⁻⁶
    # and loses up to 2.5 × 10⁻⁵.
    function gain(method, ω, ν; steps = 2000)
        wave = SemilinearProblem((rate, u, t) -> (rate .= im .* ν .* u), DiagonalLinear([im * ω]))
        u = [1.0 + 0.0im]
        stepper = TimeStepper(wave, u; method)
        foreach(_ -> step!(u, stepper, 1.0), 1:steps)
        return log(abs(u[1])) / steps
    end
    gains(method) = [gain(method, ω, ν) for ω in [-3:0.5:-1.5; -1:0.05:1; 1.5:0.5:3], ν in 0.1:0.1:1]
    for method in [ModifiedLawson.(Ref(LawsonDP54()), 0:2); GeneralizedLawson(LawsonDP54(), 1)]
        @test maximum(gains(method)) < 1.3e-5
    end
    new = gains(GeneralizedLawson())
    @test maximum(new) < 3.5e-6
    @test minimum(new) > -2.8e-5
end

@testset "the modified integrating factor on a pair of fields" begin
    # The equation z′ = (iω − γ)z + iz²z̄/5 on the real and imaginary parts, with a slow, a fast and a damped wave.
    ω, γ = [0.7, 40.0, 40.0], [0.0, 0.0, 60.0]
    force!(rate, z, t) = (rate .= im .* abs2.(z) .* z ./ 5)
    function pair!(rate, u, t)
        rate[1] .= .-(u[1] .^ 2 .+ u[2] .^ 2) .* u[2] ./ 5
        rate[2] .= (u[1] .^ 2 .+ u[2] .^ 2) .* u[1] ./ 5
    end
    for q in 0:2, method in (ModifiedLawson(LawsonDP54(), q), GeneralizedLawson(LawsonRK4(), max(q, 1)))
        z, u = [1.0 + 0.5im, 0.3 - 1.0im, 1.0im], ([1.0, 0.3, 0.0], [0.5, -1.0, 1.0])
        evolve!(z, SemilinearProblem(force!, DiagonalLinear(im .* ω .- γ)), 3.0; method, step = 0.2)
        evolve!(u, SemilinearProblem(pair!, PairLinear(-γ, -ω, ω, -γ)), 3.0; method, step = 0.2)
        @test complex.(u...) ≈ z rtol = 1e-12
    end
end

@testset "pairs given by numbers" begin
    # They are the same for all waves.
    for method in [LAWSON; VARIANTS; OTHERS]
        a, b = ([0.4, 0.1], [0.0, 0.2]), ([0.4, 0.1], [0.0, 0.2])
        spring!(rate, u, t) = (rate[1] .= 0; rate[2] .= .-u[1] .^ 3)
        evolve!(a, SemilinearProblem(spring!, PairLinear(0, 1, -2, -0.1)), 3.0; method, step = 0.1)
        evolve!(b, SemilinearProblem(spring!, PairLinear([0, 0], [1, 1], [-2, -2], [-0.1, -0.1])), 3.0; method, step = 0.1)
        @test a == b
    end
end

@testset "a pair near its critical damping" begin
    # x″ + 2ωx′ + ω²x = 0 with x(0) = 0 and x′(0) = 1 has the solution t exp(−ωt).
    ω = sqrt(9.81)
    u = ([0.0], [1.0])
    evolve!(u, SemilinearProblem(nothing!, PairLinear(0, 1, -ω^2, -2ω)), 1.0; rtol = 1e-8)
    @test u[1] ≈ [exp(-ω)] rtol = 1e-14
    # Here 10⁻¹⁴ separates the eigenvalues. A tolerance that followed this small number would let the error reach 0.3.
    forced = SemilinearProblem((rate, u, t) -> (rate[1][1] = sin(20t); rate[2][1] = 0), PairLinear(-1.0, 1.0, 0.0, -1.0 - 1e-14))
    x(t) = t * exp(-t) + (sin(20t) - 20cos(20t) + 20exp(-t)) / 401
    u = ([0.0], [1.0])
    evolve!(u, forced, 2.0; rtol = 1e-8)
    @test u[1] ≈ [x(2)] atol = 1e-8
end

@testset "a pair with damping, growth and a double eigenvalue" begin
    # [a b; c d] with eigenvalues −1 ± 2i, −3 and 1, and the double −1
    a, b, c, d = [-1.0, -2.0, -1.0], [4.0, 3.0, 1.0], [-1.0, 1.0, 0.0], [-1.0, 0.0, -1.0]
    problem = SemilinearProblem(nothing!, PairLinear(a, b, c, d))
    t = 1.5
    e, s = exp(-t), exp(-t)
    expected = ([e * cos(2t), (3exp(-3t) + exp(t)) / 4, e], [-e * sin(2t) / 2, (exp(t) - exp(-3t)) / 4, 0.0])
    for method in [LAWSON; VARIANTS; OTHERS]
        u = (ones(3), zeros(3))
        evolve!(u, problem, t; method, step = 0.5)
        @test difference(u, expected) < 2e-14
    end
end

@testset "a slow field beside a very fast one" begin
    # [a b; c d] = [−1 b; b −s] with the eigenvalues −1 + bε and −s − bε, where ε(s − 1 + bε) = b
    for T in (Float32, Float64), s in T[1e3, 1e6, 1e16], b in T[0, 0.5]
        B, S = big(b), big(s)
        ε = 2B / (S - 1 + sqrt((S - 1)^2 + 4B^2))
        exact = exp(-1 + B * ε) / (1 + ε^2)
        u = (T[1], T[0])
        step!(u, TimeStepper(SemilinearProblem(nothing!, PairLinear(-1, b, b, -s)), u; method = ETDRK4()), 1)
        @test u[1][1] ≈ exact rtol = 4eps(T)
        @test u[2][1] ≈ ε * exact rtol = 8eps(T)
    end
    ones!(rate, u, t) = foreach(x -> fill!(x, 1), rate)
    u = ([0.0], [0.0])
    step!(u, TimeStepper(SemilinearProblem(ones!, PairLinear(-1e160, 0, 0, -1e160)), u; method = ETDRK4()), 1)
    @test u[1] ≈ u[2] ≈ [1e-160]
end

@testset "the functions φ for every index and size" begin
    for j in (0:4..., 10, 20), r in (0.01, 0.9, 1.1, 2.9, 3.1, 9.0, 11.0, 19.0, 21.0, 60.0), direction in (1, -1, im, cispi(0.75))
        z = r * direction
        @test phi(j, z) ≈ phi(j, big(z)) rtol = 1e-14
    end
    # In single precision the squares of 1/j! lose their digits from j = 21 on, and vanish from j = 24 on.
    for j in (14, 23, 25), z in (0.5f0, -13.9f0, 13im, 23)
        @test phi(j, ComplexF32(z)) ≈ phi(j, big(ComplexF32(z))) rtol = 1f-6
    end
    # Just above the largest exponent of exp(z) the quotient by a power of z is still finite.
    for (j, z) in ((1, 710.0), (2, 720.0), (3, 725.0 + 1im), (1, 89f0), (2, -1 + 95f0))
        @test phi(j, z) isa typeof(z)
        @test phi(j, z) ≈ phi(j, big(z)) rtol = 4eps(real(typeof(z)))
    end
    @test phi(0, 710.0) == phi(1, 800.0) == Inf
    # Near a nonzero multiple of 2πi the imaginary part of phi(1, iθ) must keep its 2 sin²(θ/2)/θ accuracy.
    θ32 = 6.283272f0
    @test imag(phi(1, im * θ32)) ≈ Float32(2 * sin(big(θ32) / 2)^2 / big(θ32)) rtol = 1f-5
    θ64 = 6.2831853109048765
    @test imag(phi(1, im * θ64)) ≈ Float64(2 * sin(big(θ64) / 2)^2 / big(θ64)) rtol = 1e-12
    # Extreme BigFloat positive argument where exp(z) overflows but exp(z)/z remains representable.
    zb = log(floatmax(BigFloat)) + 1
    @test isfinite(phi(1, zb))
    @test phi(1, zb) ≈ exp(zb - log(zb)) rtol = 1e-60
    # Explicit non-finite domain behavior.
    @test phi(1, Inf) == Inf && phi(1, -Inf) == 0.0 && phi(1, -Inf + 2.0im) == 0.0 + 0.0im
    @test isnan(phi(1, NaN)) && isnan(real(phi(1, Inf + 1.0im))) && isnan(imag(phi(1, Inf + 1.0im)))
    # The same on 2 × 2 blocks of eigenvalues x ± √y, close together or well apart: φ_j = E I + O W with W² = y I.
    for j in 1:3, x in (0.0, 0.76, -0.76, 1.8, -3.0, -40.0), y in (0, 1e-20, -1e-20, 1e-3, -1e-3, 0.5, -0.5, 30, -30, -1e4)
        E, O = WaveTimeSteppers.phi_pair(j, x, Float64(y), x^2 - y)
        X, Y = big(x), big(Float64(y))
        e, o = WaveTimeSteppers.phi_pair(j, X, Y, X^2 - Y)
        size = max(abs(e), sqrt(abs(Y)) * abs(o))
        @test abs(E - e) < 2e-14 * size && abs(O - o) < 5e-15 * max(abs(o), size)
    end
end

@testset "requests that cannot be met" begin
    u = ones(3)
    solve(L, u; kwargs...) = evolve!(u, SemilinearProblem(nothing!, L), 1.0; kwargs...)
    @test_throws "use a complex state" solve(DiagonalLinear([1im, 0, 0]), u)
    @test_throws "size" solve(DiagonalLinear([-1.0, -2.0]), u)
    @test_throws "only 1" solve(DiagonalLinear(-1.0, -1.0), u)
    @test_throws "two fields" solve(PairLinear(0, 1, -1, 0), u)
    @test_throws "same shape" solve(PairLinear(0, 1, -1, 0), (ones(3), ones(4)))
    @test_throws "floating-point" solve(NoLinear(), [1, 2, 3])
    @test_throws "empty" solve(NoLinear(), Float64[])
    @test_throws "numbers or arrays" PairLinear(0, "1", 0, 0)
    @test_throws "OptimizedLawson serves complex fields" solve(NoLinear(), u; method = OptimizedLawson(LawsonDP54()))
    @test_throws "degree" ModifiedLawson(LawsonDP54(), 3)
    @test_throws "degree" GeneralizedLawson(LawsonDP54(), 0)
    @test_throws "the integer 0, 1 or 2 (got 1.0)" ModifiedLawson(LawsonDP54(), 1.0)
    @test_throws "the integer 1 or 2 (got 1.0)" GeneralizedLawson(LawsonDP54(), 1.0)
    @test_throws "write [1.0] for a single number" solve(NoLinear(), 1.0)
    @test_throws "is 6, 7, 8 or 9 (got 5)" LawsonVerner(5)
    @test_throws "is 3 or 4 (got 2)" LawsonAdamsBashforth(2)
    @test_throws "nonnegative" phi(-1, 0.5)
    struct Sea
        eta::Vector{Float64}
    end
    @test_throws "WaveTimeSteppers.components(u::Sea)" solve(NoLinear(), Sea(ones(3)))
end

end
