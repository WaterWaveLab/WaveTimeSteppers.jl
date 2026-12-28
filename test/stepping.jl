# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The choice of the steps, the warnings and the messages for the usual mistakes.

module SteppingTests

using Test, Random, WaveTimeSteppers
include("triad.jl")

@testset "a smaller tolerance gives a smaller error, with every pair and controller" begin
    for method in PAIRS, controller in (method == LawsonDP54() ? (ElementaryController(), PIController(), H211b(), H211PI()) : (PIController(),))
        tolerances = method_order(method) < 3 ? (1e-4, 1e-6) : (1e-5, 1e-8)
        errors = map(tolerances) do rtol
            u = copy(START)
            run = evolve!(u, TRIAD, 10.0; method, controller, rtol)
            @test run.time == 10.0 && run.accepted > 0
            gap(u)
        end
        @test errors[1] < 300 * tolerances[1]
        @test errors[2] < errors[1] / 20
    end
end

@testset "Ding and Kang need a force without explicit time dependence" begin
    method = DingKang43()
    calls = Ref(0)
    forcing = SemilinearProblem(DiagonalLinear([-1000.0])) do r, u, t
        calls[] += 1
        r[1] = 1000cos(t) - sin(t)
    end
    u = [1.0]
    @test_throws "ETDRK43()" evolve!(u, forcing, 5.0; method, first_step = 0.1)
    @test calls[] == 2 && u == [1.0]
    calls[] = 0
    s = TimeStepper(forcing, u; method)
    step!(u, s, 0.1)
    @test calls[] == 4
    @test_throws ArgumentError adaptive_step!(u, s, 0.1)
    @test current_time(s) == 0.1
    # Only one entry of the second field changes with time.
    pair = SemilinearProblem(PairLinear(0, 1, -1, 0)) do (p, q), u, t
        fill!(p, 0)
        fill!(q, 0)
        q[end] = t
    end
    @test_throws ArgumentError evolve!((zeros(2), ones(2)), pair, 1.0; method)
end

@testset "the force belongs to the accepted endpoint" begin
    method = DingKang43()
    calls = Ref(0)
    p = SemilinearProblem(TRIAD.linear; energy = triad_energy) do r, u, t
        calls[] += 1
        triad!(r, u, t)
    end
    # One initial force, one check, then four calls on every attempt.
    u = copy(START)
    first = evolve!(u, p, 3.0; method, first_step = 1.0, rtol = 1e-8, stop_after = 1)
    @test first.rejected > 0
    @test calls[] == first.evaluations == 2 + 4 * (first.accepted + first.rejected)
    v = copy(START)
    step!(v, TimeStepper(TRIAD, v; method = ETDRK4()), first.time)
    @test u == v
    last = evolve!(u, p, first.restart)
    @test calls[] == 2 + 4 * (1 + first.rejected + last.accepted + last.rejected)
    whole = copy(START)
    evolve!(whole, TRIAD, 3.0; method, first_step = 1.0, rtol = 1e-8)
    @test u == whole

    # A change at a pause invalidates the saved force, as in an uninterrupted run.
    change(u, t) = t > 0 && (u[1] += 0.01)
    u, v = copy(START), copy(START)
    pause = evolve!(u, p, 1.0; method, observe = change, stop_after = 1)
    evolve!(u, p, pause.restart; observe = change)
    evolve!(v, p, 1.0; method, observe = change)
    @test u == v
    s = TimeStepper(p, v; method = Relaxation(method))
    step = adaptive_step!(v, s, 0.1; rtol = 1)
    @test step.taken != 0.1 && !s.kernel.known
    before = calls[]
    adaptive_step!(v, s, 0.1; rtol = 1)
    @test calls[] == before + 5

    # The same endpoint reuse and invalidation for ETDRK54FSAL(), without the extra time-dependence probe.
    calls[] = 0
    u5 = copy(START)
    first5 = evolve!(u5, p, 3.0; method = ETDRK54FSAL(), first_step = 1.0, rtol = 1e-8, stop_after = 1)
    @test first5.rejected > 0
    @test calls[] == first5.evaluations == 1 + 6 * (first5.accepted + first5.rejected)
    v5 = copy(START)
    step!(v5, TimeStepper(TRIAD, v5; method = ETDRK54()), first5.time)
    @test u5 == v5
    last5 = evolve!(u5, p, first5.restart)
    @test calls[] == 1 + 6 * (1 + first5.rejected + last5.accepted + last5.rejected)
    whole5 = copy(START)
    evolve!(whole5, TRIAD, 3.0; method = ETDRK54FSAL(), first_step = 1.0, rtol = 1e-8)
    @test u5 == whole5
    s5 = TimeStepper(p, v5; method = Relaxation(ETDRK54FSAL()))
    step5 = adaptive_step!(v5, s5, 0.1; rtol = 1)
    @test step5.taken != 0.1 && !s5.kernel.known
    before5 = calls[]
    adaptive_step!(v5, s5, 0.1; rtol = 1)
    @test calls[] == before5 + 7
end

@testset "a run counts its evaluations" begin
    calls = Ref(0)
    counted(p) = SemilinearProblem((r, u, t) -> (calls[] += 1; p.nonlinear!(r, u, t)), p.linear; energy = p.energy, noise = p.noise)
    function check(p, u, duration; settings...)
        calls[] = 0
        run = evolve!(u, counted(p), duration; settings...)
        @test run.evaluations == calls[] > 0
        return run
    end
    run = check(TRIAD, copy(START), 3.0; first_step = 1.0, rtol = 1e-8, saveat = 0:0.1:3)   # rejected trials, samples inside the steps
    @test run.rejected > 0
    u = copy(START)
    pause = check(TRIAD, u, 3.0; stop_after = 2)
    check(TRIAD, u, pause.restart)                                                          # each call counts its own
    check(TRIAD, copy(START), 1.0; method = LawsonAdamsBashforth(4), step = 0.05)
    conserving = SemilinearProblem(TRIAD.nonlinear!, TRIAD.linear; energy = triad_energy)
    check(conserving, copy(START), 1.0; method = Relaxation(LawsonDP54()), saveat = [0.3])
    noisy = SemilinearProblem((r, u, t) -> (r .= -u .^ 3), DiagonalLinear([-1.0]); noise = WhiteNoise(0.5))
    @test check(noisy, [0.0], 1.0; step = 0.1).evaluations == 1 + 4 * 10
end

# A wave that turns 2m times in the first step brings N back to the same value at the stages of the step, as if there were
# no damping. The estimate has to see it all the same.
@testset "no wave hides its damping by turning whole times in a step, with $method" for method in (ETDRK43(), Krogstad43(), ETDRK54())
    for m in 1:6
        u, h = [1.0 + 0.0im], 0.01
        wave = SemilinearProblem((rate, u, t) -> (rate[1] = -u[1] / 2), DiagonalLinear([4π * im * m / h]))
        evolve!(u, wave, 1.0; method, first_step = h)
        @test isapprox(abs(u[1]), exp(-0.5); rtol = 0.02)
    end
    # The same for a forcing that vanishes at the ends and in the middle of each step.
    u = [0.0]
    run = evolve!(u, SemilinearProblem((rate, u, t) -> (rate[1] = sin(100π * t)^2), DiagonalLinear([0.0])), 1.0; method, atol = 1e-6, first_step = 1)
    @test isapprox(u[1], 1/2; atol = 2e-6)
end

# The exponential methods average out a force that turns with a wave faster than the steps. The pairs of order four
# find its trace in the five values of N, beside any force that is quadratic in time.
@testset "the trace of a turning force gives the change missed, with $method" for method in (ETDRK43(), Krogstad43())
    h, slow = 0.1, [0.7 - 0.2im, 0.1im, 2.0]
    function missed(L, u, turning)
        problem = SemilinearProblem((rate, u, t) -> foreach((r, B) -> (r .= slow[1] + slow[2] * t + slow[3] * t^2 .+ B), components(rate), turning(t)), L)
        stepper = TimeStepper(problem, u; method)
        k = stepper.kernel
        WaveTimeSteppers.trial!(stepper.trial, stepper.estimate, k, stepper.problem, u, WaveTimeSteppers.StepTimes(0.0, h), h, false)
        return WaveTimeSteppers.missed_change(k, stepper.problem.linear, u, stepper.trial, h, map(_ -> 1.0, components(u)), 0.0)
    end
    for λ in (100.0im, -523.0im, -3 + 1e4im), B in (1.0, 0.03im)
        @test missed(DiagonalLinear([λ]), [0.3 + 0im], t -> ([B * exp(λ * t)],)) ≈ h * abs(B * exp(h * λ)) rtol = 1e-6
    end
    # A pair of waves with the rates λ = iω₀ ± iω, of which one may keep still, and forces along both.
    for (ω₀, ω) in ((0.0, 200.0), (300.0, 300.0), (-40.0, 900.0))
        M = im .* [ω₀ ω/5; 5ω ω₀]
        L = PairLinear(([m] for m in (M[1, 1], M[1, 2], M[2, 1], M[2, 2]))...)
        waves = ω₀ == ω ? ([1/5, 1.0],) : ([1/5, 1.0], [-1/5, 1.0])        # the first turns at ω₀ + ω, the second at ω₀ − ω
        turning(t) = (v = sum(w -> exp(t .* M) * w, waves); ([v[1]], [v[2]]))
        @test missed(L, ([0.3 + 0im], [0.0im]), turning) ≈ h * maximum(abs, sum(w -> exp(h .* M) * w, waves)) rtol = 1e-6
    end
    # Two waves of the same rate, of which the second feeds the first: exp(tM) w = exp(300it) (w₁ + 40t w₂, w₂).
    fed(t) = ([cis(300t) * (1 - 40t)], [-cis(300t)])
    @test missed(PairLinear([300.0im], [40.0], [0.0], [300.0im]), ([0.3 + 0im], [0.0im]), fed) ≈ h * maximum(abs ∘ only, fed(h)) rtol = 1e-6
    # A slow force leaves no trace, whatever the frequency, and a wave that turns less than once in the step is not looked at.
    @test missed(DiagonalLinear(im .* (100.0:1e4)), zeros(ComplexF64, 9901), t -> (cis(3t),)) == 0
    @test missed(DiagonalLinear([60.0im]), [0.3 + 0im], t -> ([cis(60t)],)) == 0
end

# They must say so, once, and only then.
warnings_of(f) = (log = Test.TestLogger(min_level = Base.CoreLogging.Warn); Base.CoreLogging.with_logger(f, log); [l.message for l in log.logs])

@testset "a force that turns with a fast wave is announced, with $method" for method in (ETDRK43(), Krogstad43())
    said(problem, u, T; settings...) = warnings_of(() -> evolve!(u, problem, T; method, settings...))
    decay(u, ω) = (damping!(rate, v, t) = foreach((r, x) -> (r .= .-x ./ 2), components(rate), components(v)); SemilinearProblem(damping!, ω))
    one_wave(f, λ) = SemilinearProblem((rate, u, t) -> (rate[1] = f(u[1], t)), DiagonalLinear([λ]))
    # The damping −u/2 stands in N. The waves turn a million times in the unit of time, on one field and on a pair.
    for (u, L) in (([1.0 + 0.0im], DiagonalLinear([2e6π * im])), (([1.0], [0.0]), PairLinear([0.0], [2e5π], [-2e7π], [0.0])))
        words = said(decay(u, L), u, 0.01)
        @test length(words) == 1 && occursin("LawsonDP54()", words[1]) && occursin(string(method), words[1])
    end
    # A second harmonic fed at its own frequency grows like 1 + t/20. For slower waves the estimate would notice it.
    fed = SemilinearProblem((rate, u, t) -> (rate[1] = 0; rate[2] = u[1]^2 / 20), DiagonalLinear([-1e6im, -2e6im]))
    @test length(said(fed, ComplexF64[1, 1], 0.1)) == 1
    # A damping that grows from zero, one beside a larger constant force, and one that acts on the second wave of a pair on a current.
    @test length(said(one_wave((u, t) -> -t * u, 1e5im), [1.0 + 0im], 1.0; rtol = 1e-6)) == 1
    h = (0.0101e-6 / 0.0085)^(1 / 4)
    @test length(said(one_wave((u, t) -> -0.004u - 0.0045, 52π * im / h), [1.0 + 0im], 20h; rtol = 1e-6)) == 1
    # A damping that returns every sixteen steps, whose length the second wave keeps constant.
    H = (0.0101e-6 / 32^2)^(1 / 4)
    returns = SemilinearProblem((rate, u, t) -> (rate[1] = -cospi((t / H - 11.5) / 16)^8 * u[1] / 16; rate[2] = 32im * u[2]), DiagonalLinear([5e5im, 0.0im]))
    @test length(said(returns, ComplexF64[1, 1], 1024H)) == 1
    ω = 1e5im
    current = SemilinearProblem((rate, u, t) -> (rate[1][1] = (u[2][1] - u[1][1]) / 4; rate[2][1] = -rate[1][1]), PairLinear([ω], [-ω], [-ω], [ω]))
    @test length(said(current, ([2.0 + 0im], [0.0im]), 1.0; rtol = 1e-6)) == 1
    # A pause does not repeat the warning, and a damping that begins after a much shorter step is found at once.
    fast, u = DiagonalLinear([2e6π * im]), [1.0 + 0.0im]
    equal = (; first_step = 0.01, max_step = 0.01)
    @test length(warnings_of(() -> evolve!(u, decay(u, fast), evolve!(u, decay(u, fast), 0.02; method, stop_after = 1, equal...).restart))) == 1
    begun, u = Ref(false), [1.0 + 0.0im]
    s = TimeStepper(one_wave((u, t) -> begun[] ? -u / 2 : zero(u), 2e6π * im), u; method)
    for h in (0.01, 0.01, 1e-7)
        @test adaptive_step!(u, s, h).taken == h
    end
    begun[] = true
    @test length(warnings_of(() -> adaptive_step!(u, s, 0.01))) == 1
    # A pause or a step of a given length changes nothing in the choice of the steps that are looked at.
    h = 1 / 64
    late = one_wave((u, t) -> t > 3h ? -u / 2 : zero(u), 2e6π * im)
    for pause in 1:4
        u = [1.0 + 0.0im]
        @test length(warnings_of(() -> evolve!(u, late, evolve!(u, late, 4h; method, first_step = h, max_step = h, rtol = 1e-5, stop_after = pause).restart))) == 1
    end
    u = [1.0 + 0.0im]
    s = TimeStepper(late, u; method)
    @test length(warnings_of(() -> (foreach(_ -> adaptive_step!(u, s, h; rtol = 1e-5), 1:2); step!(u, s, 2h); adaptive_step!(u, s, h; rtol = 1e-5)))) == 1
    # A trial that no relaxation can bring back to the energy is not a step, and gives no warning.
    pulse = SemilinearProblem((rate, u, t) -> (rate[1] = 50im * u[1]; rate[2] = 0.75 < t < 0.9), DiagonalLinear([0.0im, 2e6π * im]); energy = u -> abs2(u[1]))
    u = ComplexF64[1, 0]
    s = TimeStepper(pulse, u; method = Relaxation(method))
    @test isempty(warnings_of(() -> adaptive_step!(u, s, 1.0; rtol = 10.0, atol = 1e-5))) && 0 < current_time(s) < 0.75
    # A relaxation that repeats stages to end at the final time leaves the number in the warning as it was.
    driven = SemilinearProblem((rate, u, t) -> (rate[1] = im * u[1]; rate[2] = cis(2e6π * t)), DiagonalLinear([0.0im, 2e6π * im]); energy = u -> abs2(u[1]))
    words = map(m -> warnings_of(() -> evolve!(ComplexF64[1, 0], driven, 1.0; method = m, first_step = 1.0, rtol = 1.0, atol = 1e-5)), (method, Relaxation(method)))
    @test length(words[1]) == 1 && replace(words[2][1], string(Relaxation(method)) => string(method)) == words[1][1]
    # Nothing is missed when the damping stands in L, when the steps resolve the wave, and when a harmonic is bound to a slow wave.
    @test isempty(said(SemilinearProblem((rate, u, t) -> (rate .= 0), DiagonalLinear([-0.5 + 2e6π * im])), [1.0 + 0.0im], 0.01))
    @test isempty(said(decay([1.0 + 0.0im], DiagonalLinear([2π * im])), [1.0 + 0.0im], 0.1))
    @test isempty(said(SemilinearProblem((rate, u, t) -> (rate[1] = 0; rate[2] = u[1]^2), DiagonalLinear([-1.0im, -1000.0im])), ComplexF64[1, 1/998im], 1.0; rtol = 1e-4))
    # A pendulum pushes a thousand fast free waves. By chance the turns of some of them fit the steps.
    function pushed(rate, u, t)
        rate .= real(u[1])^2 + im * real(u[2])
        rate[1], rate[2] = u[2], -sin(real(u[1]))
    end
    waves = DiagonalLinear(im .* [0; 0; exp.(range(log(1e2), log(1e6); length = 1000))])
    @test isempty(said(SemilinearProblem(pushed, waves), ComplexF64[0; 1.9; fill(0.01, 1000)], 5.0; rtol = 1e-3, atol = 1e-5))
end

@testset "the number of equal steps follows the numbers given" begin
    still = SemilinearProblem((rate, u, t) -> fill!(rate, 0))
    count(duration, step; u = [0.0], start...) = evolve!(u, still, duration; step, method = LawsonRK4(), start...).accepted
    @test count(0.9, 0.3) == count(0.6, 0.2) == count(2.1, 0.7) == 3
    @test count(0.3f0, 0.1f0) == count(0.3f0, 0.1f0; u = [0f0]) == 3
    @test count(1, 0.1) == 10 && count(1000, 0.01) == 100_000
    @test count(2.0000008, 1.0; u = [0f0]) == 3               # the time has more digits than the state
    @test count((1e9, 1e9 + 0.2), 0.01) == 20
    @test count(0.0124, 0.0122; start_time = 1e12) == 2       # the duration is known better than the clock
    @test count(1.002e-4, 1e-4; start_time = 1e9) == 2
    @test count(2.0000008, 1f0) == 3
    @test count(3f0, 1f-6; u = [0f0]) == 3_000_000            # more steps than single precision can tell apart
    @test_throws "would never end" count(1, 1e-30)
    @test_throws "nearer origin" count(1.0, 0.1; start_time = 1e16)
    @test count(1e4, 1e3; start_time = 1e16) == 10
    # Steps that the clock does not see would evaluate N(u, t) many times at one instant.
    tide = SemilinearProblem((rate, u, t) -> (rate[1] = sin(t)), DiagonalLinear([-1.0]))
    @test_throws "nearer origin" evolve!([1.0], tide, 200; start_time = 1e16, step = 0.5)
    @test_throws "nearer origin" evolve!([1.0], tide, 200; start_time = 1e16)
    @test_throws "nearer origin" adaptive_step!([1.0], TimeStepper(tide, [1.0]; start_time = 1e16), 0.1)
    @test_throws "nearer origin" evolve!([1.0], tide, 200; start_time = 1e16, method = LawsonRK4(), step = 1.1)
    pause = evolve!([1.0], tide, 200; start_time = 1e16, method = LawsonRK4(), step = 2.0, stop_after = 1).restart
    @test_throws "nearer origin" evolve!(copy(pause.state), tide, pause; step = 0.1)
    let u = [1.0], stepper = TimeStepper(tide, u; start_time = 1e16)
        step!(u, stepper, 2.0)
        @test_throws "nearer origin" step!(u, stepper, 0.1)
        @test current_time(stepper) == 1e16 + 2
    end
    # The numbers given may be more precise than the clock, exact, or far from zero.
    @test count(big"0.28", big"0.01") == count(28 // 100, 1 // 100) == 28
    @test count(1 + 1e-15, 1) == 2
    @test evolve!([1.0], tide, (1e15, 1e15 + 13.25); method = LawsonRK4(), step = 1.0).accepted == 14
    # A time of saveat far from zero is a step of the run when only the rounding of the clock separates them.
    noisy = SemilinearProblem((rate, u, t) -> fill!(rate, 0), DiagonalLinear(-1.0); noise = WhiteNoise(0.1))
    run = evolve!([0.0], noisy, 0.02; start_time = 1e9, step = 1e-5, saveat = [1e9 + 0.01])
    @test length(run.samples) == 1
end

@testset "a run that cannot advance stops" begin
    # u′ = u + u² from u(0) = 1 becomes infinite at t = log 2, near which the steps shrink to nothing.
    blow = SemilinearProblem((rate, u, t) -> (rate .= u .^ 2), DiagonalLinear([1.0]))
    seen = Float64[]
    @test_throws "singular" evolve!([1.0], blow, 1; method = Krogstad43(), observe = (u, t) -> push!(seen, t))
    @test allunique(seen)
    @test seen[end] ≈ log(2) rtol = 1e-6
    # The message names the lengths that were tried. The next one is too short for a clock far from its origin.
    turning, u = SemilinearProblem((rate, u, t) -> (rate[1] = im * u[1])), [1.0 + 0.0im]
    s = TimeStepper(turning, u; method = ETDRK43(), start_time = 1e16)
    @test_throws "down to the length 2.0, and the clock does not see one as short as 0.4" adaptive_step!(u, s, 2.0; rtol = 1e-12)
    # A time that is zero among the numbers of the state would leave the state as it is for ever.
    u = ComplexF32[1]
    @test_throws "choose another unit of time" step!(u, TimeStepper(turning, u), 1e-50)
    @test_throws "choose another unit of time" evolve!(u, turning, 1e-50)
    @test_throws "choose another unit of time" evolve!(u, turning, 1; first_step = 1e-50)
end

@testset "a run of no duration, and a longest step" begin
    seen = Float64[]
    logged = SemilinearProblem((rate, u, t) -> (push!(seen, t); fill!(rate, 1)))
    run = evolve!([0.0], logged, 0)                          # a zero field gives no scale, and needs none yet
    @test run.time == 0 && evolve!([0.0], logged, run.restart; until = 1, atol = 1e-6).time == 1
    empty!(seen)
    evolve!([1.0], logged, 100; max_step = 0.01, stop_after = 1)
    @test maximum(seen) <= 0.01
end

@testset "observation, equal steps and their number" begin
    seen = Float64[]
    u = copy(START)
    run = evolve!(u, TRIAD, 1.0; step = 0.3, method = LawsonRK4(), observe = (u, t) -> push!(seen, t))
    @test run.accepted == 4 && run.smallest ≈ run.largest ≈ 0.25
    @test seen == [0.0, 0.25, 0.5, 0.75, 1.0]
    @test evolve!(u, TRIAD, 0.0).accepted == 0
    @test evolve!(u, TRIAD, 0.0; step = 0.1).accepted == 0
    stepper = TimeStepper(TRIAD, u)
    result = adaptive_step!(u, stepper, 0.1; rtol = 1e-8, atol = 1e-10)
    @test current_time(stepper) == result.taken <= 0.1 && result.error <= 1
end

@testset "the step is kept while it is about right" begin
    lengths(problem, u; kwargs...) = (t = Float64[]; evolve!(u, problem, 10.0; observe = (u, s) -> push!(t, s), kwargs...); diff(t))
    free_law = ElementaryController()
    kept, free = lengths(TRIAD, copy(START); rtol = 1e-9), lengths(TRIAD, copy(START); rtol = 1e-9, controller = free_law)
    changes(h) = count(!isapprox(1; rtol = 1e-9), h[2:end] ./ h[1:end-1])
    @test changes(kept) < changes(free) / 6
    ratios = kept[2:end-1] ./ kept[1:end-2]                  # the last step ends at the final time
    @test all(r -> r <= 0.95 || isapprox(r, 1; rtol = 1e-9) || r >= 1.2, ratios)
    accuracy(; kwargs...) = (u = copy(START); evolve!(u, TRIAD, 10.0; rtol = 1e-9, kwargs...); gap(u))
    @test accuracy() < 2accuracy(controller = free_law)
    pendulum = SemilinearProblem((rate, u, t) -> (rate[1] = u[2]; rate[2] = -sin(u[1])))      # nothing to compute again
    @test lengths(pendulum, [0.0, 1.0]) == lengths(pendulum, [0.0, 1.0]; controller = PIController())
    @test lengths(TRIAD, copy(START)) == lengths(TRIAD, copy(START); controller = SteadyController())
end

@testset "the error is measured alike on small and large waves" begin
    # Beyond 10¹⁹ and below 10⁻²³ the squares overflow or vanish in single precision.
    for size in (2f0^-80, 1f0, 2f0^80), (old, new) in ((2, 1), (1, 2), (2im, 1))
        @test WaveTimeSteppers.relative_square(size, old * size, new * size, 0f0, 1f0) == 0.25f0
    end
    # At the ends of the range of the numbers, where squares, sums and products lose their digits.
    for T in (Float32, Float64)
        tiny, huge = nextfloat(zero(T)), floatmax(T)
        old, new = T(0.69) * sqrt(tiny) * (1 + im), T(0.72) * sqrt(tiny)
        @test WaveTimeSteppers.relative_square(T(0.9) * old, old, new, zero(T), one(T)) ≈ 0.81
        @test WaveTimeSteppers.relative_square(huge, huge, huge, huge, one(T)) == 0.25
        @test WaveTimeSteppers.relative_square(tiny, tiny, tiny, zero(T), T(0.5)) == 4
        @test WaveTimeSteppers.relative_square(tiny, zero(T), zero(T), zero(T), one(T)) == Inf
        @test WaveTimeSteppers.relative_square(huge, complex(huge, huge), zero(T), zero(T), T(0.5)) ≈ 2
        @test WaveTimeSteppers.relative_square(tiny, complex(tiny, tiny), zero(T), zero(T), one(T)) ≈ 0.5
    end
end

@testset "messages for the usual mistakes" begin
    run(problem = TRIAD, u = copy(START), T = 1.0; kwargs...) = evolve!(u, problem, T; kwargs...)
    @test_throws "give equal steps with step" run(; method = LawsonRK4())
    @test_throws "rate .= ..." run(SemilinearProblem((rate, u, t) -> (rate = im .* u; nothing)))
    @test_throws "changed the state u" run(SemilinearProblem((rate, u, t) -> (rate .= 0; u .*= 2)))
    @test_throws "initial state" run(TRIAD, [NaN + 0im, 0, 0])
    @test_throws "atol = a, a number" run(TRIAD, zeros(ComplexF64, 3))
    @test_throws "atol = (a₁, a₂)" run(SemilinearProblem((r, u, t) -> foreach(x -> fill!(x, 1), r)), (ones(2), zeros(2)))
    @test_throws "one number for each of the 1 fields" run(; atol = (1, 2))
    @test_throws "saveat must lie between" run(; saveat = 2.0)
    @test_throws "max_steps = 3" run(; max_steps = 3)
    @test_throws "max_steps = 3" run(; max_steps = 3, step = 0.1)
    @test_throws "positive" run(; step = -0.1)
    @test_throws "do not use rtol and max_step" run(; step = 0.1, rtol = 1e-8, max_step = 2)
    @test_throws "no keyword dt; it takes method, step, rtol" run(; dt = 0.1)
    @test_throws "gives the start already" run(TRIAD, copy(START), (0, 1); start_time = 5)
    for wrong in (() -> ModifiedLawson(ETDRK4(), 1), () -> GeneralizedLawson(Krogstad4(), 1), () -> OptimizedLawson(3), () -> ModifiedLawson(ClassicalRK4(), 1))
        @test_throws "takes a Lawson Runge–Kutta method" wrong()
    end
    @test_throws "singular" run(SemilinearProblem((rate, u, t) -> rate .= u .^ 2), [1.0], 2.0)
    @test_throws "has no energy" WaveTimeSteppers.energy(SemilinearProblem(triad!), START)
    @test_throws "take a step" interpolate!(similar(START), TimeStepper(TRIAD, START), 0.0)
    @test_throws DimensionMismatch step!(zeros(ComplexF64, 4), TimeStepper(TRIAD, START), 0.1)
    @test_throws "must be a time-stepping method" run(; method = :RK4)
    # A wrong argument leaves the state as it was.
    u = copy(START)
    @test_throws "a law such as PIController() (got :pi)" evolve!(u, TRIAD, 1.0; controller = :pi)
    @test_throws "a positive atol" evolve!(u, TRIAD, 1.0; rtol = 0, atol = 0)
    @test_throws "must not be negative" adaptive_step!(u, TimeStepper(TRIAD, u), 0.1; max_retries = -1)
    @test_throws "start_time must be finite" TimeStepper(TRIAD, u; start_time = NaN)
    @test_throws "down to the length 5.0" adaptive_step!(u, TimeStepper(TRIAD, u), 5.0; rtol = 1e-12, max_retries = 0)
    @test u == START
end

@testset "what is known of the last step" begin
    stepper(f, u; kwargs...) = TimeStepper(SemilinearProblem((r, u, t) -> fill!(r, f(t)); kwargs...), u; method = ClassicalRK4(), rng = Xoshiro(1))
    u = [0.0]
    s = stepper(t -> 1.0, u)
    step!(u, s, 1.0)
    for (out, t) in (([9.0, 9.0], 0.5), ([9.0, 9.0], 1.0), (([9.0], [9.0]), 0.0), (Float64[], 0.5))
        @test_throws DimensionMismatch interpolate!(out, s, t)
    end
    @test interpolate!(Float32[9], s, 0.5) == [0.5f0]
    # A step that fails leaves the last one as it was. A state changed by hand no longer belongs to it.
    u = [0.0]
    s = stepper(t -> t > 1 ? Inf : 1.0, u)
    step!(u, s, 1.0)
    @test_throws DomainError step!(u, s, 1.0)
    @test interpolate!([9.0], s, 1.0) ≈ [1.0] && interpolate!([9.0], s, 0.5) ≈ [0.5]
    u[1] = 5
    @test_throws DomainError step!(u, s, 1.0)
    @test_throws "take a step" interpolate!([9.0], s, 1.0)
    step!(u, s, -0.5)
    @test interpolate!([9.0], s, 1.0) == [5.0]
    u[1] = 7
    step!(u, s, 0.0)
    @test_throws "take a step" interpolate!([9.0], s, 0.5)
    # A generalized factor holds the polynomial of one step, which a later trial replaces. The solution is 1 + t.
    driven = SemilinearProblem((rate, u, t) -> fill!(rate, 101 + 100t), DiagonalLinear(-100))
    s = TimeStepper(driven, [1.0]; method = GeneralizedLawson(LawsonBS32(), 1))
    u = step!(step!([1.0], s, 0.001), s, 0.2)
    @test interpolate!([0.0], s, 0.101) ≈ [1.101]
    @test_throws "down to the length" adaptive_step!(u, s, 2.0; rtol = 1e-6, max_retries = 0)
    @test_throws "no longer known" interpolate!([0.0], s, 0.101)
    @test interpolate!([0.0], s, 0.201) == u && interpolate!([0.0], s, 0.001) ≈ [1.001]
    step!(u, s, 0.2)
    @test interpolate!([0.0], s, 0.3) ≈ [1.3]
    @test_throws "leaves the range of the clock" step!([0.0], TimeStepper(driven, [0.0]; start_time = 1e308), 1e308)
    # Nor does the random increment of a step that fails reach the start of the last one.
    u = [0.0]
    s = stepper(t -> t > 1 ? Inf : 1.0, u; noise = WhiteNoise(1.0))
    step!(u, s, 1.0)
    @test_throws DomainError step!(u, s, 1.0)
    @test interpolate!([9.0], s, 0.0) == [0.0] && interpolate!([9.0], s, 1.0) == u != [1.0]
    # The time 1/4 is met on the way to 1/2 only.
    u = [0.0]
    s = stepper(t -> t == 0.25 ? Inf : 1.0, u)
    step!(u, s, 1.0)
    @test_throws "inside the last step" interpolate!([9.0], s, 0.5)
    far = TimeStepper(SemilinearProblem((r, u, t) -> fill!(r, 1)), u; start_time = 1e308)
    @test_throws "range of the clock" step!(u, far, 1e308)
end

@testset "a wave released from rest needs no absolute tolerance" begin
    K = [0.0, 1.0, 2.0]
    problem = SemilinearProblem((rate, u, t) -> (rate[1] .= 0; rate[2] .= u[1] .^ 2), PairLinear(0, K, -9.81, 0))
    u = ([0.0, 0.1, 0.05], zeros(3))
    run = evolve!(u, problem, 1.0)
    @test 1 < run.accepted < 100
    # Beside a mean level of 1 cm the potential of the mean flow only drifts, even with a very weak friction.
    level = SemilinearProblem((rate, u, t) -> (rate[1][1] = 0; rate[2][1] = sin(3t)), PairLinear(0.0, 0.0, -9.81, -1e-10))
    u = ([0.01], [0.0])
    evolve!(u, level, 4)
    @test u[2][1] ≈ -9.81 * 0.01 * 4 + (1 - cos(12)) / 3 atol = 1e-6
end

end
