# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Samples, pauses and restarts, and the past that a method keeps.

module RestartTests

using Test, Random, WaveTimeSteppers
include("triad.jl")

@testset "samples are accurate and do not change the run" begin
    times = [0.0, 0.123, 4.0, 9.99, 10.0]
    for method in [PAIRS; EQUAL]
        settings = method in EQUAL || method == ETDHeun21() ? (; step = 0.02) : (; rtol = 1e-9)
        u, v = copy(START), copy(START)
        run = evolve!(u, TRIAD, 10.0; method, saveat = reverse(times), settings...)
        evolve!(v, TRIAD, 10.0; method, settings...)
        @test u == v
        @test run.sample_times == times
        limit = method_order(method) < 4 || method == ClassicalRK4() ? 2e-3 : 2e-6
        @test all(gap(x, solution(t)) < limit for (x, t) in zip(run.samples, times))
        @test run.samples[1] == START && run.samples[end] == u
    end
    u = copy(START)
    run = evolve!(u, TRIAD, (3.0, 1.0); saveat = 1:3, rtol = 1e-10)       # backwards, on the clock of the problem
    @test run.time == 1.0 && run.sample_times == [3.0, 2.0, 1.0]
    evolve!(u, TRIAD, (1.0, 3.0); rtol = 1e-10)
    @test gap(u, START) < 1e-8
end

@testset "a stopped run continues bit for bit" begin
    for method in [PAIRS; EQUAL; Relaxation(LawsonDP54()); Relaxation(ModifiedLawson(LawsonCashKarp54(), 2))]
        settings = method in EQUAL ? (; step = 0.13) : (; rtol = 1e-6)
        whole, parts = copy(START), copy(START)
        run = evolve!(whole, TRIAD, 10.0; method, saveat = 0:0.25:10, settings...)
        first = evolve!(parts, TRIAD, 10.0; method, stop_after = 7, saveat = 0:0.25:10, settings...)
        @test first.accepted == 7 && first.restart.state == parts
        middle = evolve!(parts, TRIAD, first.restart; stop_after = 1)
        last = evolve!(parts, TRIAD, middle.restart)
        @test parts == whole
        @test last.time == run.time && 8 + last.accepted == run.accepted
        @test [first.samples; middle.samples; last.samples] == run.samples
        @test [first.sample_times; middle.sample_times; last.sample_times] == run.sample_times == 0:0.25:10
        further = evolve!(parts, TRIAD, last.restart; until = 12.0)
        @test further.time == 12
        @test gap(parts, solution(further.time)) < (method == ClassicalRK4() ? 5e-3 : 1e-3)
    end
end

@testset "the calls as the help prints them" begin
    common = (; method = nothing, saveat = nothing, observe = nothing, stop_after = nothing, max_steps = 10^9, rng = Random.default_rng())
    adaptive = (; rtol = 1e-6, atol = nothing, first_step = nothing, max_step = nothing, controller = nothing, common...)
    swing = SemilinearProblem((rate, u, t) -> (rate[1] = u[2]; rate[2] = -sin(u[1])))          # without a linear part
    for (problem, start, method) in ((TRIAD, START, ETDRK43()), (swing, [0.0, 1.0], LawsonDP54()))
        for (short, printed) in (((;), adaptive), ((; step = 0.05), (; step = 0.05, common...)))
            u, v, w = copy(start), copy(start), copy(start)
            evolve!(u, problem, 3.0; short...)
            evolve!(v, problem, 3.0; start_time = 0, printed...)
            pause = evolve!(w, problem, (0.0, 3.0); merge(printed, (; stop_after = 5))...).restart
            run = evolve!(w, problem, pause; until = pause.final.t, common...)
            @test u == v == w
            @test run.stepper.method == TimeStepper(problem, start; method = nothing).method == method
        end
    end
end

@testset "the samples still to come follow the restart" begin
    times(run) = run.sample_times
    u = copy(START)
    first = evolve!(u, TRIAD, 10.0; saveat = 0:10, stop_after = 1)
    second = evolve!(u, TRIAD, first.restart; until = 4.5)
    third = evolve!(u, TRIAD, second.restart; until = 12, step = 0.5)
    @test times(first) == [0] && times(second) == 1:4 && times(third) == 5:10 && isempty(third.restart.saveat)
    v = copy(second.restart.state)
    @test times(evolve!(v, TRIAD, second.restart; until = 10, saveat = [6.5, 7])) == [6.5, 7]
    v = copy(second.restart.state)
    @test isempty(times(evolve!(v, TRIAD, second.restart; until = 0)))       # they lie the other way
    # A run that turns back knows the present state only, and the samples that lie behind it are those of its own steps.
    back = SemilinearProblem((rate, u, t) -> fill!(rate, 1))
    for T in (Float64, BigFloat)
        x = T[0]
        run = evolve!(x, back, evolve!(x, back, 1.0; step = 0.25).restart; until = 0.0, saveat = [0.75, 0.5, 0.0], stop_after = 1)
        @test run.time == 0.75 && times(run) == [0.75] && only(run.samples) ≈ [0.75]
    end
    # A run without duration keeps the samples still to come, also backwards.
    for direction in (1, -1)
        x = [0.0]
        pause = evolve!(x, back, 1.0direction; step = 0.25, saveat = [0.75direction], stop_after = 1)
        none = evolve!(x, back, pause.restart; until = pause.time)
        @test none.accepted == 0 && times(evolve!(x, back, none.restart; until = 1.0direction)) == [0.75direction]
    end
    # With a random forcing a sample may lie off the steps when it comes after the new end.
    noisy, x = SemilinearProblem((rate, u, t) -> fill!(rate, 0); noise = WhiteNoise(0.1)), [0.0]
    pause = evolve!(x, noisy, 1.0; step = 0.25, saveat = [0.75], stop_after = 1)
    @test evolve!(x, noisy, pause.restart; until = 0.6).restart.saveat == [0.75]
    v = copy(second.restart.state)
    @test_throws "need not be given again" evolve!(v, TRIAD, second.restart; until = 10, saveat = 0:10)
end

@testset "a state changed between two steps is noticed" begin
    for method in (LawsonDP54(), LawsonAdamsBashforth(4), ModifiedLawson(LawsonRK4(), 2), GeneralizedLawson(LawsonRK4(), 2))
        u = copy(START)
        stepper = TimeStepper(TRIAD, u; method)
        foreach(_ -> step!(u, stepper, 0.1), 1:5)
        u .*= 1.1
        v = copy(u)
        step!(u, stepper, 0.1)
        step!(v, TimeStepper(TRIAD, v; method, start_time = 0.5), 0.1)
        @test u == v
    end
end

@testset "the past belongs to one state and one direction" begin
    growth, constant = SemilinearProblem((rate, u, t) -> copyto!(rate, u)), SemilinearProblem((rate, u, t) -> fill!(rate, 1))
    u = [1.0]
    stepper = TimeStepper(growth, u; method = LawsonRK4())
    step!(u, stepper, 0)
    u[1] = 0
    @test step!(u, stepper, 1) == [0.0]
    for time in (0, 1)                                       # an observer that changes the state, also at a pause
        u = [1.0]
        run = evolve!(u, growth, 2; step = 1, stop_after = 1, observe = (x, t) -> t == time && fill!(x, 0))
        evolve!(u, growth, run.restart)
        @test u == [0.0]
    end
    run = evolve!([1.0], constant, 2; step = 1, stop_after = 1)
    @test evolve!(copy(run.restart.state), constant, run.restart; step = 0.1).largest ≈ 0.1
    @test evolve!(copy(run.restart.state), constant, run.restart; step = nothing).time == 2
    @test evolve!(copy(run.restart.state), constant, run.restart; method = LawsonAdamsBashforth(3)).time == 2
    @test_throws "Copy the field state" evolve!([1.0], constant, run.restart)
    # A model tells the equations apart, by its value.
    decay(rate) = SemilinearProblem((du, u, t) -> (du .= -rate .* u); model = [rate])
    u, v = [1.0], [1.0]
    pause = evolve!(u, decay(1), 2; step = 1/8, stop_after = 3).restart
    @test pause.model == [1]
    @test_throws "began with another equation" evolve!(copy(u), decay(2), pause)
    @test_throws "0.375" evolve!(copy(u), SemilinearProblem((du, u, t) -> (du .= -u)), pause)
    evolve!(u, decay(1), pause)
    evolve!(v, decay(1), 2; step = 1/8)
    @test u == v
    # A field left out, or two named fields in the other order, are not the state of before.
    pair = SemilinearProblem((rate, u, t) -> (rate.η .= 1; rate.ψ .= -1))
    u, turned = (η = [1.0], ψ = [1.0]), (ψ = [1.0], η = [1.0])
    pause = evolve!(u, pair, 1; step = 1, stop_after = 1).restart
    @test u.η ≈ [2] && abs(only(u.ψ)) < 1e-15
    @test_throws "Copy the field state" evolve!((; u.ψ, u.η), pair, pause)
    @test_throws "Copy the field state" evolve!((u.η, ), pair, pause)
    stepper = TimeStepper(pair, (η = [1.0], ψ = [1.0]))
    @test_throws DimensionMismatch step!(turned, stepper, 1)
    @test_throws DimensionMismatch interpolate!(turned, evolve!((η = [1.0], ψ = [1.0]), pair, 1).stepper, 0.5)
    # The same growth from a damping and a forcing, for a method that remembers the forcing.
    forced, u = SemilinearProblem((rate, u, t) -> (rate .= 2 .* u), DiagonalLinear([-1.0])), [1.0]
    stepper = TimeStepper(forced, u; method = GeneralizedLawson(LawsonRK4(), 2))
    foreach(h -> step!(u, stepper, h), (0.1, -0.1, 0.1, 0.1, -0.2))
    @test u ≈ [1] rtol = 3e-6
    run = evolve!(BigFloat[1], forced, 1; step = 1, method = GeneralizedLawson(LawsonRK4(), 2))
    @test run.restart.memory.polynomial.older === nothing
end

@testset "a clock that starts late keeps its digits" begin
    constant, times = SemilinearProblem((rate, u, t) -> fill!(rate, 1)), 1.0f6 .+ Float32[0, 0.0625, 0.125, 0.25]
    for settings in ((;), (; step = 1), (; step = 0.01))
        u = Float32[1]
        run = evolve!(u, constant, 0.25; start_time = 1e6, saveat = times, settings...)
        @test run.time == 1.0f6 + 0.25f0 && u ≈ [1.25]
        @test run.sample_times == times && only.(run.samples) ≈ [1, 1.0625, 1.125, 1.25]
    end
    # Near t = 10⁷ the numbers of single precision are one apart. The clock keeps double precision.
    turning = SemilinearProblem((rate, u, t) -> (rate[1] = cos(3t) * u[1]))
    for start in (0, 1e4, 1e7), settings in ((;), (; step = 0.05))
        u = Float32[1]
        run = evolve!(u, turning, (start, start + 2); settings...)
        @test run.time == start + 2
        @test u[1] ≈ exp((sin(3(start + 2)) - sin(3start)) / 3) rtol = 3e-6
    end
    # The final time is the one given, although −1 + 1.1 misses 0.1 by a rounding error.
    for settings in ((;), (; step = 0.2))
        u, last = [1.0], Ref(0.0)
        run = evolve!(u, constant, (-1.0, 0.1); saveat = [0.1], observe = (u, t) -> (last[] = t), settings...)
        @test run.time == last[] == only(run.sample_times) == 0.1
        @test evolve!(u, constant, run.restart).time == 0.1 && evolve!(u, constant, run.restart; until = 0.7).time == 0.7
    end
    # The last stage of a step sees the time that the clock shows at its end, where the next step begins.
    seen = Float64[]
    logged = SemilinearProblem((rate, u, t) -> (push!(seen, t); fill!(rate, 1)))
    for method in (LawsonDP54(), LawsonBS32(), LawsonRK4(), ETDRK4(), ClassicalRK4()), h in (0.3, 0.1), direction in (1, -1)
        run = evolve!([1.0], logged, (-1.0direction, 0.1direction); method, step = h)
        @test seen[end] == run.time == 0.1direction
    end
    # Far from its origin, where the numbers are four apart, a run still ends at the time given and goes on from there.
    # Continued beyond its end it takes the steps asked for, and a run without steps loses none of those before.
    for T in (Float32, Float64), direction in (1, -1)
        σ, on = direction, Ref(false)
        switched = SemilinearProblem((rate, u, t) -> (push!(seen, t); fill!(rate, on[] ? σ : 0)))
        u = T[0]
        far = evolve!(u, switched, (-2.0^54 * σ, 1.0σ); method = LawsonRK4(), step = 2.0^55)
        on[] = true
        empty!(seen)
        near = evolve!(u, switched, far.restart; until = 2σ, step = 0.25, stop_after = 1)
        @test seen[1] == σ && near.time == 1.25σ && u[1] ≈ 0.25
        none = evolve!(u, switched, near.restart; until = near.time)
        @test none.accepted == 0 && none.time == 1.25σ
        next = evolve!(u, switched, none.restart; until = 2σ)
        @test next.accepted == 3 && next.time == 2σ && u[1] ≈ 1
        step!(u, next.stepper, 4σ)
        @test current_time(next.stepper) == 6σ && u[1] ≈ 5
        @test interpolate!(T[0], next.stepper, 3σ) ≈ [2] && interpolate!(T[0], next.stepper, 2σ) ≈ [1]
    end
    # Towards a new end a run counts from the time where it begins: the limits of the steps, the samples and the lengths
    # that the clock can follow are those of a run that starts there.
    still, u = SemilinearProblem((rate, u, t) -> fill!(rate, 0)), [7.0]
    far = evolve!(u, still, (-2.0^54, 1.0); step = 2.0^55).restart
    @test evolve!(u, still, far; until = 2.0, first_step = 0.125, max_step = 0.125).largest == 0.125
    near = evolve!(u, still, far; until = 2.0, step = 0.125, saveat = [2.0], stop_after = 1)
    @test near.time == 1.125 && isempty(near.samples)
    @test_throws "outside the last step" interpolate!([0.0], near.stepper, 1.1251)
    @test evolve!(u, still, evolve!(u, still, (1.0, 2.0); step = 0.25).restart; until = nextfloat(1.0)).time == nextfloat(1.0)
    v = Float32[1]
    @test_throws "choose another unit of time" evolve!(v, still, evolve!(v, still, (-1.0, 0.0); step = 1.0).restart; until = 1e-50)
    # The numbers of equal steps may lie anywhere among the numbers of the clock.
    @test evolve!(u, still, (-2.0^54, 2.0^54 + 4); step = 2.0^54 + 4, stop_after = 1).time == 2
    @test evolve!(u, still, 1e308; step = 2e307, stop_after = 2).time ≈ 4e307
    @test evolve!(u, still, 1e-200; step = 1e-200, saveat = [5e-201, 1e-200]).sample_times == [5e-201, 1e-200]
    # The times that an observer saw are the ends of the steps, wherever the run began.
    shown = Float64[]
    run = evolve!([0.0], constant, (-4.0, 0.1); step = 0.1, observe = (u, t) -> push!(shown, t))
    @test only(interpolate!([0.0], run.stepper, shown[end-1])) ≈ 4 && only(interpolate!([0.0], run.stepper, 0)) ≈ 4
    run = evolve!([1.0], constant, 0.3; start_time = 1000, step = 0.1, saveat = 1000 .+ (0:3) ./ 10)
    @test only.(run.samples) ≈ [1, 1.1, 1.2, 1.3]
    @test_throws "between 1000.0 and 1000.3" evolve!([1.0], constant, 0.3; start_time = 1000, saveat = 1000.31)
end

@testset "a pause leaves no trace, and the way of choosing the steps may change" begin
    rotation = SemilinearProblem((rate, u, t) -> (rate[1] = -u[2]; rate[2] = u[1]); energy = u -> sum(abs2, u))
    for method in (Relaxation(LawsonRK4()), Relaxation(LawsonDP54()), LawsonAdamsBashforth(4), ModifiedLawson(LawsonDP54(), 2), GeneralizedLawson()),
        settings in ((; step = 0.5), (;))
        haskey(settings, :step) || has_error_estimate(method) || continue
        u, v = [1.0, 0.0], [1.0, 0.0]
        whole, first = evolve!(u, rotation, 10; method, settings...), evolve!(v, rotation, 10; method, stop_after = 7, settings...)
        second = evolve!(v, rotation, first.restart)
        @test v == u && second.time == whole.time && first.accepted + second.accepted == whole.accepted
    end
    # The forcing begins at t = 1, after the pause: only the new choice of the steps can follow it.
    late = SemilinearProblem((rate, u, t) -> (rate[1] = t > 1 ? 10sin(20(t - 1)) : 0.0))
    for (before, after) in ((; step = 0.5) => (; rtol = 1e-10), (; rtol = 1e-3) => (; step = 0.01), (; step = 0.5) => (; max_step = 0.01))
        u = [1.0]
        pause = evolve!(u, late, 1; before...).restart
        evolve!(u, late, pause; until = 2, after...)
        @test u[1] ≈ 1 + (1 - cos(20)) / 2 rtol = 1e-7
    end
    # The default absolute tolerance is that of the start, until another rtol asks for a new one.
    floor(restart) = only(restart.steps.floors)
    u = [1.0]
    grow = SemilinearProblem((rate, u, t) -> (rate .= u))
    one = evolve!(u, grow, 1; rtol = 1e-4).restart
    two = evolve!(u, grow, one; until = 2).restart
    rest = evolve!(u, grow, two).restart                     # nothing left to do
    three = evolve!(u, grow, rest; until = 3, rtol = 1e-6).restart
    @test floor(one) == floor(two) == floor(rest) == 1e-6
    # A list of tolerances changed after the run does not change what the restart remembers.
    list, u = [1.0], [1.0]
    pause = evolve!(u, grow, 2; atol = list, rtol = 0.0, stop_after = 1).restart
    list[1] = 1e-8
    @test only(evolve!(u, grow, pause; atol = list).restart.steps.floors) == 1e-8
    @test floor(three) ≈ 1e-8 * exp(2) rtol = 1e-3
end

@testset "an output inside a long step is as accurate as the steps" begin
    # The strongly damped mode u′ = −1000(u − cos t) − sin t follows cos t, in steps of fifty damping times.
    balance = SemilinearProblem((rate, u, t) -> (rate[1] = 1000cos(t) - sin(t)), DiagonalLinear([-1000.0]))
    for method in (GeneralizedLawson(), ModifiedLawson(LawsonDP54(), 2))
        u = [1.0]
        run = evolve!(u, balance, 3; method, saveat = 0.05:0.1:2.95)
        @test maximum(abs(x[1] - cos(t)) for (x, t) in zip(run.samples, run.sample_times)) < 5e-6
        @test abs(u[1] - cos(3)) < 5e-6
    end
end

@testset "a pause does not shorten the steps that follow" begin
    # The size of both waves never changes. The right length of the step is then the same at all times.
    turning = SemilinearProblem((rate, u, t) -> (@. rate = -im * abs2(u) * u), DiagonalLinear([-2.0im]))
    circling = SemilinearProblem((rate, u, t) -> (@. rate = -im * u))
    for problem in (turning, circling), controller in (nothing, PIController(), H211b(), SteadyController()),
        method in (ETDRK43(), DingKang43(), ETDRK54(), ETDRK54FSAL(), LawsonDP54(), Relaxation(LawsonDP54()))
        problem = method isa Relaxation ? SemilinearProblem(problem.nonlinear!, problem.linear; energy = u -> sum(abs2, u)) : problem
        lengths = Float64[]
        clock = Ref(0.0)
        watch(u, t) = (push!(lengths, t - clock[]); clock[] = t)
        u = [1.0 + 0.0im]
        evolve!(u, problem, 60.0; method, controller, observe = watch)
        right = lengths[end-1]
        restart = evolve!([1.0 + 0.0im], problem, 20.0; method, controller).restart
        for until in (30.03, 41.7, 60.0)
            empty!(lengths); clock[] = restart.time.t
            restart = evolve!(copy(restart.state), problem, restart; until, observe = watch).restart
            @test maximum(lengths) >= 0.94right && lengths[end÷2] >= 0.94right
        end
    end
end

end
