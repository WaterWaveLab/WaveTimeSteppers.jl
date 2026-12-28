# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Random forcing: exact statistics of linear waves for every step, second order in the mean for nonlinear ones.

module NoiseTests

using Test, Random, Statistics, LinearAlgebra, WaveTimeSteppers

nothing!(rate, u, t) = foreach(x -> fill!(x, 0), components(rate))
within(x, mean, deviation, n) = abs(x - mean) < 5 * deviation / sqrt(n)      # five standard errors
const M = 40_000

@testset "a damped wave reaches the variance σ²/(2γ), whatever the step" begin
    σ, γ = 0.7, 0.4
    problem = SemilinearProblem(nothing!, DiagonalLinear(fill(-γ + 3im, M)); noise = WhiteNoise(σ))
    for h in (0.1, 5.0)
        u = zeros(ComplexF64, M)
        run = evolve!(u, problem, 40.0; step = h, method = LawsonRK4(), rng = Xoshiro(1), saveat = 5h)
        exact(t) = σ^2 * (1 - exp(-2γ * t)) / 2γ
        for (x, t) in ((only(run.samples), 5h), (u, 40.0))
            @test within(mean(abs2, x), exact(t), exact(t), M)               # |u|² has an exponential law
            @test within(abs(mean(x .^ 2)), 0, sqrt(2) * exact(t), M)        # no preferred phase
        end
    end
end

@testset "forcing alone raises Σ|u|² at the rate Σσ²" begin
    σ = [0.0, 0.5, 1.5]
    problem = SemilinearProblem(nothing!; noise = WhiteNoise(reshape(σ, 3, 1)))
    u = zeros(ComplexF32, 3, M)
    @test_throws DimensionMismatch evolve!(u, problem, 1.0; step = 0.5)
    problem = SemilinearProblem(nothing!; noise = WhiteNoise(repeat(σ, 1, M)))
    evolve!(u, problem, 2.0; step = 0.5, rng = Xoshiro(2))
    @test all(iszero, u[1, :])
    @test all(within(mean(abs2, u[i, :]), 2σ[i]^2, 2σ[i]^2, M) for i in 2:3)
    v = zeros(M)
    evolve!(v, SemilinearProblem(nothing!; noise = WhiteNoise(0.5)), 2.0; step = 0.5, rng = Xoshiro(3))
    @test within(mean(abs2, v), 0.5, sqrt(2) * 0.5, M)                       # a real field, with E W² = t
end

@testset "a random pressure on water waves" begin
    # The mean of g|η|² + K|ψ|² grows at the constant rate Kσ², and the covariance is that of the exact formula.
    g, K, σ, h, n = 9.81, 1.7, 0.3, 0.9, 4
    problem = SemilinearProblem(nothing!, PairLinear(0, K, -g, 0); noise = WhiteNoise(0, σ))
    u = (zeros(ComplexF64, M), zeros(ComplexF64, M))
    evolve!(u, problem, n * h; step = h, rng = Xoshiro(4))
    E = K * σ^2 * n * h
    @test within(mean(@. g * abs2(u[1]) + K * abs2(u[2])), E, E, M)
    p, q, r = WaveTimeSteppers.noise_covariance(0.0, K, -g, 0.0, 0.0, σ, n * h)
    @test g * p + K * r ≈ E rtol = 1e-13
    @test within(mean(abs2, u[1]), p, p, M) && within(mean(abs2, u[2]), r, r, M)
    @test within(abs(mean(@. u[2] * conj(u[1])) - q), 0, sqrt(2p * r), M)
end

# A generator that returns prepared numbers. With the values 0 and ±√3, which have the first five moments of a normal
# number, taken in all combinations and weighted, a mean value is a sum and not a sample.
struct Prepared <: AbstractRNG
    values::Vector{Vector{Float64}}
end
Random.randn!(r::Prepared, x::Vector{Float64}) = copyto!(x, popfirst!(r.values))
Random.randn!(r::Prepared, x::Vector{ComplexF64}) = (x .= complex.(popfirst!(r.values), popfirst!(r.values)) ./ sqrt(2); x)

# The mean of f after n steps of length h from a state with one mode, for a problem that draws two normal numbers at a time.
function mean_after(f, start, problem, n, h; method = LawsonRK4())
    digit(i, j) = (i ÷ 3^(j - 1)) % 3
    N = 3^4n
    values = [[(0.0, sqrt(3), -sqrt(3))[digit(i, j)+1] for i in 0:N-1] for j in 1:4n]
    weights = [prod(j -> digit(i, j) == 0 ? 2 / 3 : 1 / 6, 1:4n) for i in 0:N-1]
    u = start isa Tuple ? map(x -> fill(x, N), start) : fill(start, N)
    stepper = TimeStepper(problem, u; method, rng = Prepared(values))
    foreach(_ -> step!(u, stepper, h), 1:n)
    @assert isempty(stepper.rng.values)
    return sum(weights .* f.(components(u)...))
end

@testset "second order in the mean for nonlinear equations, without sampling" begin
    wave = SemilinearProblem((rate, u, t) -> (@. rate = (0.3 - 0.8im) * abs2(u) * u + 0.4im * conj(u)), DiagonalLinear(-0.7 + 1.3im);
                             noise = WhiteNoise(0.9))
    pair = SemilinearProblem((rate, u, t) -> (rate[1] .= u[1] .* u[2] ./ 2; rate[2] .= .-u[1] .^ 3), PairLinear(-0.1, 1.2, -0.9, -0.6);
                             noise = WhiteNoise(0.5, 0.8))
    for (problem, start, f) in ((wave, 0.6 + 0.2im, z -> abs2(z)^2 + real(z^2)), (pair, (0.6, -0.4), (x, y) -> x^2 * y + y^2 + x))
        change(h) = mean_after(f, start, problem, 1, h) - mean_after(f, start, problem, 2, h / 2)
        differences = change.((0.04, 0.02, 0.01))
        @test all(e -> 2.8 < e < 3.2, log2.(abs.(differences[1:2] ./ differences[2:3])))         # h³ in one step
    end

    # du = −(u + u³) dt + σ dW has the stationary density exp(−(u² + u⁴/2)/σ²). A kick from every point of a grid, one step of
    # the method and another kick give the transition probabilities, and their stationary law the error of E u².
    σ, x = 0.8, collect(range(-4, 4; length = 401))
    density = @. exp(-(x^2 + x^4 / 2) / σ^2)
    exact = sum(density .* x .^ 2) / sum(density)
    problem = SemilinearProblem((rate, u, t) -> (rate .= .-u .^ 3), DiagonalLinear(-1.0))
    errors = map((0.1, 0.05, 0.025)) do h
        y = copy(x)
        step!(y, TimeStepper(problem, y; method = LawsonRK4()), h)
        s² = σ^2 * tanh(h) / 2
        kick(from) = (P = [exp(-(a - b)^2 / 2s²) for a in x, b in from]; P ./ sum(P; dims = 1))
        A = [kick(y) * kick(x) - I; ones(1, length(x))]
        law = A \ [zeros(length(x)); 1.0]
        sum(law .* x .^ 2) - exact
    end
    @test all(e -> 1.8 < e < 2.2, log2.(abs.(errors[1:2] ./ errors[2:3])))
    @test abs(errors[1]) < 0.01exact
end

@testset "the two increments of a step have the exact covariance together" begin
    first_covariance, second_covariance = WaveTimeSteppers.first_covariance, WaveTimeSteppers.second_covariance
    covariance, half = WaveTimeSteppers.noise_covariance, WaveTimeSteppers.half_deviation
    for L in ([0 1.7; -9.8 0], [-0.3 1.7; -9.8 -0.1], [-60.0 1; -1 -0.01], [0.4 1; -2 0.1]), h in (1e-3, 0.3, 4.0), σ in ([0, 1.0], [0.6, -0.3])
        C₁, C₂, C = map((first_covariance, second_covariance, covariance)) do f
            p, q, r = f(L[1, 1], L[1, 2], L[2, 1], L[2, 2], σ..., h)
            [p q; q r]
        end
        E = exp(h * L)
        @test E * C₁ * E' + C₂ ≈ C rtol = 1e-12
        @test all(eigvals(Symmetric(C₂ - C / 2)) .> -1e-12norm(C)) && all(eigvals(Symmetric(C₁)) .> -1e-12norm(C₁))
        @test norm(C₁) <= h / 2 * norm(σ)^2 * maximum(s -> opnorm(exp(-s * L))^2, (0, h)) * (1 + 1e-9) || any(<(0), real(eigvals(L)))
        h == 1e-3 && @test norm(C₁ - h / 2 * σ * σ') < 0.1h * norm(σ)^2 && norm(C₂ - h / 2 * σ * σ') < 0.1h * norm(σ)^2
    end
    for ν in (-3.0, -1e-9, 0.0, 2.0), h in (0.1, 5.0)
        @test half(h, ν)^2 * (1 + exp(2h * ν)) ≈ h * phi(1, 2h * ν)
    end
end

@testset "the same seed gives the same path, also after a pause" begin
    problem = SemilinearProblem((rate, u, t) -> (rate .= -im .* abs2.(u) .* u), DiagonalLinear(-im .* (1:4) .- 0.1); noise = WhiteNoise(0.2))
    path(seed) = (u = ones(ComplexF64, 4); evolve!(u, problem, 3.0; step = 0.1, method = ETDRK4(), rng = Xoshiro(seed)); u)
    @test path(5) == path(5) != path(6)
    u = ones(ComplexF64, 4)
    run = evolve!(u, problem, 3.0; step = 0.1, method = ETDRK4(), rng = Xoshiro(5), stop_after = 11)
    v = copy(u)
    evolve!(v, problem, run.restart; rng = nothing)
    evolve!(u, problem, run.restart)
    @test u == path(5)
    @test v == u
end

@testset "extreme rates" begin
    deviation, covariance = WaveTimeSteppers.half_deviation, WaveTimeSteppers.noise_covariance
    @test deviation(1.0, 400.0) ≈ deviation(1.0, -400.0) ≈ 1 / sqrt(800)
    @test deviation(2.0, -1e300) ≈ sqrt(1 / 2e300)
    # Overflowing product h * |ν| and subnormal h at ν = 0 must preserve finite nonzero standard deviations.
    @test deviation(1f20, -1f20) ≈ inv(sqrt(2f0) * 1f10) rtol = 1f-6
    @test deviation(1e200, -1e200) ≈ inv(sqrt(2.0) * 1e100) rtol = 1e-14
    hb = 2 * sqrt(floatmax(BigFloat))
    @test deviation(hb, -hb) ≈ inv(sqrt(BigFloat(2)) * sqrt(hb)) rtol = 1e-60
    @test deviation(nextfloat(0f0), 0f0) ≈ sqrt(nextfloat(0f0)) / sqrt(2f0) rtol = 1f-6
    @test deviation(nextfloat(0.0), 0.0) ≈ sqrt(nextfloat(0.0)) / sqrt(2.0) rtol = 1e-14
    u32 = zeros(Float32, 256)
    p32 = SemilinearProblem(nothing!, DiagonalLinear(-1f20); noise = WhiteNoise(1f0))
    step!(u32, TimeStepper(p32, u32; method = LawsonRK4(), rng = Xoshiro(88)), 1f20)
    @test count(!iszero, u32) == 256
    @test within(mean(abs2, u32), 5f-21, sqrt(2f0) * 5f-21, 256)
    p, q, r = covariance(0.0f0, 1.0f6, -1.0f6, 0.0f0, 0.0f0, 1.0f0, 1.0f0)
    @test p + r ≈ 1 rtol = 1e-5                              # a rotation keeps the total variance
    @test p ≈ r rtol = 1e-4
    @test isnan(first(covariance(-1e308, 1e308, 0.0, -1e308, 0.0, 1.0, 1.0)))
    # Unrepresentable kick standard deviations fail before mutating u or consuming RNG state.
    rng_pair = Xoshiro(99)
    rng_ref = copy(rng_pair)
    up = ([1.0], [2.0])
    sp = TimeStepper(SemilinearProblem(nothing!, PairLinear(-1e308, 1e308, 0.0, -1e308); noise = WhiteNoise(0.0, 1.0)), up; rng = rng_pair)
    @test_throws DomainError step!(up, sp, 1.0)
    @test up == ([1.0], [2.0]) && current_time(sp) == 0 && rand(rng_pair) == rand(rng_ref)
    u = [1.0]
    stepper = TimeStepper(SemilinearProblem(nothing!, DiagonalLinear(1e3); noise = WhiteNoise(1)), u)
    @test_throws "forward in time" step!(u, stepper, -1)
    @test_throws "infinite" step!(u, stepper, 1)
    @test u == [1.0] && current_time(stepper) == 0           # a refused step changes nothing
end

@testset "requests that a random forcing cannot meet" begin
    u = ones(ComplexF64, 4)
    problem = SemilinearProblem(nothing!, DiagonalLinear(-1.0); noise = WhiteNoise(0.2), energy = norm)
    @test_throws "needs equal steps" evolve!(copy(u), problem, 1.0)
    @test_throws "ends of the steps only" evolve!(copy(u), problem, 1.0; step = 0.1, saveat = 0.55)
    # The samples that lie beyond this part of the run wait for the next one.
    v = copy(u)
    part = evolve!(v, problem, 1.0; step = 0.1, stop_after = 2, saveat = (0.6, 0.8))
    @test evolve!(v, problem, part.restart; until = 0.58).time == 0.58
    @test_throws "forward in time" evolve!(copy(u), problem, -1.0; step = 0.1)
    @test_throws "smooth past" evolve!(copy(u), problem, 1.0; step = 0.1, method = LawsonAdamsBashforth(3))
    @test_throws "without damping and noise" evolve!(copy(u), problem, 1.0; step = 0.1, method = Relaxation(LawsonRK4()))
    @test_throws "needs an amplitude" WhiteNoise()
    @test_throws "WhiteNoise(0, σ)" evolve!((u, u), SemilinearProblem(nothing!, PairLinear(0, 1, -1, 0); noise = WhiteNoise(0.1)), 1.0; step = 0.1)
    @test_throws "WhiteNoise(0, σ)" evolve!((u, u), SemilinearProblem(nothing!, PairLinear(0, 1, -1, 0); noise = WhiteNoise(nothing, 0.1)), 1.0; step = 0.1)
end

end
