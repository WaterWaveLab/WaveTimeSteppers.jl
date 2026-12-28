# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Steps that keep an energy.

module RelaxationTests

using Test, Random, WaveTimeSteppers
include("triad.jl")

@testset "relaxation keeps the energy" begin
    E = triad_energy(START)
    for method in (LawsonBS32(), LawsonDP54(), LawsonVerner(8), ETDHeun21(), DingKang43(), ETDRK54(), ETDRK54FSAL(), OptimizedLawson(LawsonDP54())), frame in (:physical, :interaction)
        u = copy(START)
        run = evolve!(u, TRIAD, 50.0; method = Relaxation(method; frame), rtol = 1e-5)
        @test abs(triad_energy(u) - E) <= 8eps(E)
        @test run.time == 50
        v = copy(START)
        evolve!(v, TRIAD, 50.0; method, rtol = 1e-5)
        @test abs(triad_energy(v) - E) > 100eps(E)       # which the method alone does not do
    end
    for h in (0.2, 0.1)                                  # the order is kept
        u = copy(START)
        run = evolve!(u, TRIAD, 10.0; method = Relaxation(LawsonRK4()), step = h)
        @test gap(u, solution(run.time)) < 0.02h^4
    end
    for (method, settings) in (LawsonDP54() => (; rtol = 1e-8), LawsonBS32() => (; rtol = 1e-7), LawsonRK4() => (; step = 0.03))
        u, times = copy(START), [0.01, 3.3, 9.995]
        run = evolve!(u, TRIAD, 10.0; method = Relaxation(method), saveat = times, settings...)
        @test run.time == 10 && gap(u) < 2e-5
        @test all(((x, t),) -> abs(triad_energy(x) - E) <= 8eps(E) && gap(x, solution(t)) < 2e-5, zip(run.samples, times))
    end
    rotation = SemilinearProblem((rate, u, t) -> (rate[1] = -u[2]; rate[2] = u[1]); energy = u -> sum(abs2, u))
    for method in (LawsonDP54(), LawsonRK4())                # a single long step, whose length is far from γ = 1
        run = evolve!([1.0, 0.0], rotation, 1; method = Relaxation(method), step = 1, saveat = [0.5, 1])
        @test run.time == 1 && run.sample_times == [0.5, 1] && all(x -> sum(abs2, x) ≈ 1, run.samples)
    end
    # A look inside a step leaves the next steps as they are, although the search there may find a larger rounding error.
    start = [1.0, 14 * 0.1]
    shifted = SemilinearProblem((rate, u, t) -> (rate[1] = -u[2]; rate[2] = u[1]);
                                energy = u -> sum(abs2, u) - sum(abs2, start))
    @test allequal(map((false, true)) do look
        u, stepper = copy(start), TimeStepper(shifted, start; method = Relaxation(LawsonRK4()))
        step!(u, stepper, 0.1)
        look && interpolate!(similar(u), stepper, 0.031)
        step!(u, stepper, 0.1)
        (u, current_time(stepper))
    end)
    @test_throws "max_steps = 1" evolve!([1.0, 0.0], rotation, 10; method = Relaxation(LawsonDP54()), max_steps = 1)
    @test_throws "takes a time-stepping method" Relaxation(Relaxation(LawsonRK4()))
    damped = SemilinearProblem(triad!, DiagonalLinear([-0.1, 0, 0] .- im .* ω); energy = triad_energy)
    @test_throws "without damping" TimeStepper(damped, START; method = Relaxation(LawsonDP54()))
    @test_throws "needs equal steps" Relaxation(LawsonAdamsBashforth(3))
    @test_throws "needs the conserved energy" TimeStepper(SemilinearProblem(triad!), START; method = Relaxation(LawsonDP54()))
end

@testset "relaxation ends at the time asked" begin
    # Equal steps of the length γh do not fill the duration. The last two share what is left, and none is very short.
    duffing = SemilinearProblem((rate, u, t) -> (rate[1] = -2im * real(u[1])^3), DiagonalLinear([-1.0im]);
                                energy = u -> abs2(u[1]) / 2 + real(u[1])^4 / 2)
    start = 1.5 + 0.0im
    exact = [start]
    evolve!(exact, duffing, 2; method = LawsonVerner(8), rtol = 1e-13)
    errors = map((0.02, 0.01)) do step
        u = [start]
        run = evolve!(u, duffing, 2; method = Relaxation(ETDRK4()), step, saveat = [1e-9])
        @test run.time == 2 && run.smallest > step / 3
        # Up to the sample the energy changes by its rounding error alone.
        @test all(x -> isapprox(duffing.energy(x), duffing.energy([start]); rtol = 1e-14), (u, run.samples[1]))
        abs(u[1] - exact[1])
    end
    @test 3.8 < log2(errors[1] / errors[2]) < 4.2
    # A step lasts γh, which may be longer than h. None passes the final time, in either direction.
    rotation = SemilinearProblem((rate, u, t) -> (rate[1] = -u[2]; rate[2] = u[1]); energy = u -> sum(abs2, u))
    function advances(problem, u, T, method; settings...)
        times = Float64[]
        evolve!(u, problem, T; method = Relaxation(method), observe = (u, t) -> push!(times, t), settings...)
        return times[end] == T && all(>(0), sign(T) .* diff(times))
    end
    whole = filter(!iszero, -80:80)
    @test all(T -> advances(rotation, [1.0, 0.0], T, LawsonRK4(); step = 1), whole)
    @test all(T -> advances(rotation, [1.0, 0.0], T, LawsonBS32(); rtol = 0.1, first_step = 1, max_step = 1), whole)
    @test all(T -> advances(rotation, [1.0, 0.0], T, LawsonDP54(); rtol = 0.1, first_step = 0.5, max_step = 0.5), (0.500001, -0.500001))
    for H in (2f0^125, 2.0^1021), sign in (1, -1)             # close to the largest numbers
        slow = SemilinearProblem((rate, u, t) -> (rate[1] = im * u[1] / H); energy = u -> abs2(u[1]))
        @test advances(slow, [complex(one(H))], sign * 1.005 * Float64(H), ETDRK43(); rtol = 1, first_step = H, max_step = H)
    end
    # The residual of the energy may vanish exactly at an end of the interval of the search.
    probe = 1 / 4096
    for root in (1 - probe, 1 + probe), r in (1.0, -1.0)
        @test WaveTimeSteppers.chord_root(γ -> γ == root ? 0.0 : r, r, 0.0) == (root, 0.0)
    end
    # The search covers the whole tenth on both sides, and no more.
    for (energy, root) in ((γ -> γ * (γ - 1.095)) => 1.095, (γ -> (γ - 0.905) * (2.1 - γ)) => 0.905, (γ -> γ * (γ - 1.11)) => NaN)
        @test first(WaveTimeSteppers.chord_root(energy, energy(1.0), eps())) ≈ root rtol = 1e-15 nans = true
    end
end

@testset "relaxation where the energy is zero, is all linear, or is not conserved" begin
    evaluations = Ref(0)
    pendulum(E) = SemilinearProblem((rate, u, t) -> (rate[1] = u[2]; rate[2] = -sin(u[1])); energy = u -> (evaluations[] += 1; E(u)))
    good, angles = pendulum(u -> u[2]^2 / 2 - cos(u[1])), (π / 2, 0.0, Float64(π))
    for angle in angles, (method, settings) in (LawsonRK4() => (; step = 0.1), LawsonDP54() => (; rtol = 1e-6, atol = 1e-9))
        u = [angle, 0.0]                                     # from the horizontal, where the energy is zero, or at rest
        evaluations[] = 0
        run = evolve!(u, good, 50.0; method = Relaxation(method), settings...)
        @test abs(u[2]^2 / 2 - cos(u[1]) + cos(angle)) < 1e-15 && run.time == 50
        @test evaluations[] < 8 * run.accepted
    end
    waves = SemilinearProblem((rate, u, t) -> fill!(rate, 0), DiagonalLinear([-1.0im, -2.7im]); energy = u -> sum(abs2, u))
    for frame in (:physical, :interaction)
        u = [1.0 + 0.0im, 0.3 + 0.0im]
        evolve!(u, waves, 100.0; method = Relaxation(LawsonRK4(); frame), step = 0.5)
        @test u ≈ [cis(-100), 0.3cis(-270)] rtol = 1e-12
    end
    bad = pendulum(u -> u[2]^2 + cos(u[1]))
    @test_throws "conserves the `energy`" evolve!([1.0, 0.5], bad, 5.0; method = Relaxation(LawsonRK4()), step = 0.1)
    @test_throws "conserves the `energy`" evolve!([1.0, 0.5], bad, 5.0; method = Relaxation(LawsonDP54()))
    # In steps so short that each loses no more energy than a rounding error, the loss is seen all the same.
    decay = SemilinearProblem((rate, u, t) -> (rate[1] = -u[1]); energy = u -> u[1]^2 / 2)
    @test_throws "conserves the `energy`" evolve!([1f0], decay, 0.1f0; method = Relaxation(LawsonRK4()), step = 5f-7)
end

@testset "relaxation accepts a state at rest that rounding errors move" begin
    # The pendulum at θ = 2π rests, but sin(2π) is not zero in floating-point numbers.
    pendulum(energy) = SemilinearProblem((rate, u, t) -> (rate[1] = u[2]; rate[2] = -sin(u[1])); energy)
    for potential in (θ -> 1 - cos(θ), θ -> 2sin(θ / 2)^2, θ -> -cos(θ)), T in (Float64, Float32),
        settings in ((; step = T(0.1)), (;))
        u = T[2π, 0]
        evolve!(u, pendulum(u -> u[2]^2 / 2 + potential(u[1])), 100; method = Relaxation(LawsonDP54()), settings...)
        @test abs(u[1] - T(2π)) + abs(u[2]) < 100 * sqrt(eps(T))
    end
    # Water at rest in two fields, a depth of one and a flux that only a rounding error feeds.
    lake = SemilinearProblem(((r, q), (H, Q), t) -> (r[1] = -Q[1]; q[1] = 9.81 * (H[1] - 1) + 1e-17);
                             energy = ((H, Q),) -> Q[1]^2 / 2 + 9.81 * (H[1] - 1)^2 / 2)
    H, Q = evolve!(([1.0], [0.0]), lake, 50.0; method = Relaxation(LawsonDP54()), step = 0.05).restart.state
    @test abs(H[1] - 1) + abs(Q[1]) < 1e-14
end

end
