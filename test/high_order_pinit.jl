# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module HighOrderPinitTests

using Test, LinearAlgebra, WaveTimeSteppers
using DoubleFloats: Double64
const W = WaveTimeSteppers

zero_rate!(r, u, t) = fill!(r, 0)
decay!(r, u, t) = (r .= -u .^ 2)
split_decay!(r, u, t) = (r .= u .- u .^ 2)
const split = SemilinearProblem(split_decay!, DiagonalLinear(-1))

function endpoint(p, method, initial, duration, n)
    u = copy(initial)
    evolve!(u, p, duration; method, step = abs(duration) / n)
    u
end

# Compare global errors at a fixed time, using guard digits to resolve
# even the smallest differences. Check both refinements independently.
function slopes(p, m, initial, duration, exact, steps)
    e = map(n -> norm(endpoint(p, m, initial, duration, n) - exact, Inf), steps)
    log2.(e[1:2] ./ e[2:3])
end

@testset "Euler prediction and spectral correction" begin
    @test method_order(SDC()) == 5
    @test !has_error_estimate(SDC(sweeps = 0))
    @test has_error_estimate(SDC(sweeps = 1))
    @test_throws ArgumentError SDC(nodes = :left)
    @test_throws ArgumentError SDC(num_nodes = 1)
    @test_throws ArgumentError SDC(scheme = :trapezoid)
    @test_throws ArgumentError SDC(sweeps = -1)
    @test_throws ArgumentError evolve!([1.0], split, 1; method = SDC(sweeps = 0))
    setprecision(256) do
        t = BigFloat(1)/4
        for (nodes, limit) in ((:lobatto, 6), (:radau, 7), (:legendre, 8))
            @test method_order(SDC(; nodes, num_nodes = 4, sweeps = 10)) == limit
            for scheme in (:explicit, :imex, :implicit), order in (4, 6, 8)
                m = SDC(; nodes, num_nodes = order ÷ 2 + 1, scheme, sweeps = order - 1)
                @test method_order(m) == order
                observed = slopes(split, m, BigFloat[1], t, BigFloat[4//5], (32, 64, 128))
                # The early ratios include the next power of h.
                @test abs(observed[1] - order) < 0.25
                @test abs(observed[2] - order) < 0.15
            end
        end
    end
    p = SemilinearProblem(decay!)
    @test endpoint(p, SDC(scheme = :imex), [1.0], 1.0, 32) ==
          endpoint(p, SDC(scheme = :explicit), [1.0], 1.0, 32)
    for nodes in (:radau, :legendre)
        @test endpoint(p, SDC(; nodes, num_nodes = 1), [1.0], 0.1, 16)[1] ≈ 1/1.1 atol = 0.001
    end
    # Refuse a noncontractive backward Euler update without changing u.
    grow = SemilinearProblem((r, u, t) -> (r .= 10 .* u))
    u = [1.0]
    s = TimeStepper(grow, u; method = SDC(num_nodes = 2, scheme = :implicit))
    @test_throws DomainError step!(u, s, 0.2)
    @test u == [1.0]
    @test adaptive_step!(u, s, 0.2; rtol = 1e-5).rejected > 0
end

@testset "Stiff heat modes and operator solves" begin
    # The sum and difference decay at rates one and a thousand.
    A = [-500.5 499.5; 499.5 -500.5]
    p = SemilinearProblem(zero_rate!, MatrixLinear(A))
    for m in (SDC(), SDC(scheme = :implicit), LaguerreStep())
        @test endpoint(p, m, [2.0, 0.0], 1.0, 64) ≈ fill(exp(-1), 2) atol = 2e-8
    end
    solves = Ref(0)
    function shifted!(v, rhs, a)
        solves[] += 1
        v .= rhs ./ (1 + a)
    end
    op = OperatorLinear((v, u) -> (v .= -u), shifted!)
    q = SemilinearProblem(split_decay!, op)
    for m in (SDC(), SDC(scheme = :explicit), SDC(scheme = :implicit), LaguerreStep())
        @test endpoint(q, m, [1.0], 0.25, 64) ≈ [0.8] atol = 1e-9
    end
    solves[] = 0
    u = [1.0]
    step!(u, TimeStepper(SemilinearProblem(zero_rate!, op), u; method = LaguerreStep(6)), 0.1)
    @test solves[] == 6
    @test abs(u[1] - exp(-0.1)) < 1e-9
    s = TimeStepper(p, [2.0, 0.0]; method = LaguerreStep())
    u = [2.0, 0.0]
    step!(u, s, 0.01)
    factor = s.kernel.cache.factor
    interpolate!(similar(u), s, 0.005)
    @test s.kernel.cache.factor === factor
    step!(u, s, 0.01)
    @test factor !== nothing && s.kernel.cache.factor === factor
    step!(u, s, 0.02)
    @test s.kernel.cache.factor !== factor
end

@testset "Paired oscillators, relaxation and error estimates" begin
    p = SemilinearProblem(PairLinear(0, 1, -1, 0); energy = u -> u[1][1]^2 + u[2][1]^2) do r, u, t
        fill!(r[1], 0)
        fill!(r[2], 0)
    end
    for m in (SDC(), LaguerreStep(), TaylorMethod())
        u = ([1.0], [0.0])
        evolve!(u, p, 1; method = m, step = 1/64)
        @test u[1][1] ≈ cos(1) atol = 2e-8
        @test u[2][1] ≈ -sin(1) atol = 2e-8
        v = [1.0]
        s = TimeStepper(split, v; method = m)
        h = 0.0625
        step!(v, s, h)
        @test v == endpoint(split, m, [1.0], h, 1)
        x = [1.0]
        a = TimeStepper(split, x; method = m)
        adaptive_step!(x, a, h; atol = 1.0, rtol = 0)
        if m isa SDC
            prev = endpoint(split, SDC(sweeps = m.sweeps-1), [1.0], h, 1)
            @test a.estimate == v - prev
        elseif m isa LaguerreStep
            @test a.estimate == last(a.kernel.endpoint) .* last(a.kernel.modes)
        else
            @test a.estimate == [(-h)^m.order]
        end
    end
    u = ([1.0], [0.0])
    result = evolve!(u, p, 1; method = Relaxation(SDC()), step = 0.1)
    @test result.time == 1
    @test abs(p.energy(u) - 1) < 2e-14
end

@testset "Precision, adaptive rejection, samples and restart" begin
    incomplete = SemilinearProblem((r, x, t) -> (r[1] = 0))
    changes_state = SemilinearProblem((r, x, t) -> (x[1] = 0; r .= x))
    for method in (SDC(), TaylorMethod(), LaguerreStep()), p in (incomplete, changes_state)
        @test_throws ArgumentError step!(ones(2), TimeStepper(p, ones(2); method), 0.1)
    end
    for T in (Float32, Float64, Double64, BigFloat), method in (SDC(), TaylorMethod(), LaguerreStep())
        u = T[1]
        s = TimeStepper(split, u; method)
        step!(u, s, T(1)/64)
        @test eltype(u) === T
        @test abs(u[1] - T(64)/65) < max(10eps(T), T(1e-8))
        if method isa LaguerreStep
            @test s.kernel.gamma isa T
            @test abs(W.generalized_laguerre(4, 0, inv(s.kernel.gamma))) < 16eps(T)
        elseif method isa SDC
            @test eltype(s.kernel.weights) === T
        else
            @test eltype(s.kernel.accepted[1].coeffs) === T
        end
    end
    for method in (SDC(), TaylorMethod(order = 12), LaguerreStep())
        u = [1.0]
        opts = (; method, rtol = 1e-8, first_step = 0.5, max_step = 0.5, saveat = [0.02, 0.53, 0.9])
        full = evolve!(u, split, 1; opts...)
        @test full.rejected > 0
        @test abs(u[1] - 0.5) < 1e-7
        @test maximum(abs(full.samples[i][1] - inv(1 + t)) for (i, t) in enumerate(full.sample_times)) < 1e-7
        v = [1.0]
        a = evolve!(v, split, 1; opts..., stop_after = 2)
        @test a.restart isa EvolutionRestart
        b = evolve!(v, split, a.restart)
        @test v == u
        @test vcat(a.samples, b.samples) == full.samples
        @test a.accepted + b.accepted == full.accepted
        @test a.rejected + b.rejected == full.rejected
    end
end

@testset "Normalized Taylor coefficients" begin
    @test_throws ArgumentError TaylorJet(Float64[])
    @test_throws ArgumentError TaylorJet(1.0, -1)
    @test_throws ArgumentError TaylorMethod(order = 0)
    @test_throws DomainError inv(TaylorJet([0, 1]))
    @test_throws DomainError sqrt(TaylorJet([0, 1]))
    @test_throws DomainError log(TaylorJet([0, 1]))
    x = TaylorJet([1//1, 2//1, 3//1])
    @test taylor_eval(x, 1//2) == 11//4
    @test (x * x).coeffs == [1, 4, 10]
    @test ((x + 2) - 2x).coeffs == [1, -2, -3]
    @test (x * inv(x)).coeffs == [1, 0, 0]
    @test (x / (x / 3)).coeffs == [3, 0, 0]
    @test (x^0).coeffs == [1, 0, 0]
    @test (x^(-2)).coeffs == [1, -4, 6]
    @test (x^3).coeffs == [1, 6, 21]
    @test (TaylorJet([0, 1, 2, 3])^2).coeffs == [0, 0, 1, 4]
    @test (TaylorJet([1]) * x).coeffs == x.coeffs
    z = TaylorJet(Complex{Int}[1+im, 2-im, im])
    @test real(z).coeffs == [1, 2, 0]
    @test imag(z).coeffs == [1, -1, 1]
    @test conj(z).coeffs == conj.(z.coeffs)
    @test abs2(z).coeffs == [2, 2, 7]
    @test (im * x + 1).coeffs == [1+im, 2im, 3im]
    for T in (Float32, Float64, Double64, BigFloat)
        t = TaylorJet(T[0, 1, 0, 0, 0, 0, 0])
        @test exp(t).coeffs ≈ T[1, 1, 1//2, 1//6, 1//24, 1//120, 1//720] rtol = 16eps(T)
        @test log(1+t).coeffs ≈ T[0, 1, -1//2, 1//3, -1//4, 1//5, -1//6] rtol = 16eps(T)
        @test sin(t).coeffs ≈ T[0, 1, 0, -1//6, 0, 1//120, 0] rtol = 16eps(T)
        @test cos(t).coeffs ≈ T[1, 0, -1//2, 0, 1//24, 0, -1//720] rtol = 16eps(T)
        @test tan(t).coeffs ≈ T[0, 1, 0, 1//3, 0, 2//15, 0] rtol = 16eps(T)
        @test sinh(t).coeffs ≈ T[0, 1, 0, 1//6, 0, 1//120, 0] rtol = 16eps(T)
        @test cosh(t).coeffs ≈ T[1, 0, 1//2, 0, 1//24, 0, 1//720] rtol = 16eps(T)
        @test tanh(t).coeffs ≈ T[0, 1, 0, -1//3, 0, 2//15, 0] rtol = 16eps(T)
        c = T[1, 1//2, -1//8, 1//16, -5//128, 7//256, -21//1024]
        @test sqrt(1+t).coeffs ≈ c rtol = 16eps(T)
        @test ((1+t)^(T(1)/2)).coeffs ≈ c rtol = 16eps(T)
        @test ((1+t)^(1//2)).coeffs ≈ c rtol = 16eps(T)
        s, q = sincos(t + t^2)
        @test (s^2 + q^2).coeffs ≈ one(t).coeffs atol = 64eps(T)
        @test (q + im*s).coeffs ≈ exp(im * (t + t^2)).coeffs rtol = 64eps(T)
    end
end

function pendulum!(r, u, t)
    r[1] = u[2]
    r[2] = -sin(u[1])
end

function step_allocations(p, u, method)
    s = TimeStepper(p, u; method)
    step!(u, s, 1/64)
    @allocated step!(u, s, 1/48)
end

@testset "Reuse storage after changing the step" begin
    for m in (SDC(), TaylorMethod(), LaguerreStep())
        @test step_allocations(split, [1.0], m) == 0
    end
    @test step_allocations(SemilinearProblem(pendulum!), [0.0, 2.0], TaylorMethod()) == 0
end

@testset "Taylor convergence, pendulum and interpolation" begin
    setprecision(512) do
        linear = SemilinearProblem(zero_rate!, MatrixLinear(reshape([1], 1, 1)))
        t = BigFloat(1)/2
        for order in (10, 20, 30)
            m = TaylorMethod(; order)
            @test method_order(m) == order
            observed = slopes(linear, m, BigFloat[1], t, [exp(t)], (4, 8, 16))
            @test maximum(abs.(observed .- order)) < 0.1
        end
        # Differentiate q = 4 atan(exp(t)) − π to get q′ = 2 sech(t)
        # and q″ = −sin(q). The reference uses no numerical integrator.
        t = BigFloat(1)/8
        orbit(t) = [4atan(exp(t)) - BigFloat(π), 2/cosh(t)]
        u = BigFloat[0, 2]
        r = evolve!(u, SemilinearProblem(pendulum!), t; method = TaylorMethod(order = 60),
                    rtol = big"1e-108", saveat = [t/2])
        @test r.accepted <= 10
        @test norm(u - orbit(t), Inf) < big"1e-105"
        @test norm(only(r.samples) - orbit(t/2), Inf) < big"1e-105"
        @test r.evaluations == 60r.accepted
    end
    # A failed trial, including all its rate calls, must preserve the
    # previously accepted polynomial, including for backward samples.
    p = SemilinearProblem((r, u, t) -> (r .= cos(t)))
    u = [0.0]
    s = TimeStepper(p, u; method = TaylorMethod(order = 15))
    step!(u, s, 0.25)
    @test_throws DomainError adaptive_step!(u, s, 4.0; rtol = 1e-15, max_retries = 0)
    count = s.problem.nonlinear!.evaluations
    before = copy(u)
    for t in (0.0, 0.02, 0.125, 0.21, 0.25)
        @test interpolate!(similar(u), s, t)[1] ≈ sin(t) atol = 4eps()
    end
    @test u == before && count == s.problem.nonlinear!.evaluations
    step!(u, s, -0.2)
    @test interpolate!(similar(u), s, 0.1)[1] ≈ sin(0.1)
    @test_throws DomainError interpolate!(similar(u), s, 0.3)
    wave = SemilinearProblem((r, u, t) -> (r .= im .* abs2.(u) .* u), DiagonalLinear(-2im))
    @test endpoint(wave, TaylorMethod(), ComplexF64[1], 1.0, 4) ≈ [cis(-1.0)] atol = 2e-15
    q = SemilinearProblem((r, u, t) -> (r.a .= u.b; r.b .= -u.a))
    v = (a = [1.0], b = [0.0])
    evolve!(v, q, 1; method = TaylorMethod(), step = 1/4)
    @test v.a[1] ≈ cos(1)
    @test v.b[1] ≈ -sin(1)
    @test_throws ArgumentError TimeStepper(SemilinearProblem(zero_rate!, OperatorLinear(identity, identity)),
                                           [1.0]; method = TaylorMethod())
end

function parallel_checks()
    @testset "Parareal and the consecutive fine solution" begin
        nonlinear = SemilinearProblem(decay!)
        wave = SemilinearProblem((r, u, t) -> (r .= im .* abs2.(u) .* u),
                                 DiagonalLinear(-im .* [1, 4, 9]))
        for (p, u) in ((nonlinear, [1.0]), (wave, ComplexF64[1, 0.8, 0.5]))
            coarse, fine = LawsonRK4(), LawsonDP54()
            opts = (; slices = 4, fine_step = 1/64)
            a = parareal!(copy(u), p, 1, Parareal(coarse, fine; opts...))
            b = evolve!(copy(u), p, (0, 1); method = Parareal(coarse, fine; opts..., parallel = true))
            @test a isa PararealResult
            @test a.converged && a.iterations <= 4
            @test a.slab_times == collect(0:1/4:1)
            @test a.residuals == b.residuals && a.slab_states == b.slab_states
            @test a.state == b.state
            @test a.fine_evaluations == b.fine_evaluations > a.coarse_evaluations > 0
            @test a.state !== a.slab_states[end]
            opts_fine = (; method = fine, step = opts.fine_step)
            # Exact prefix property, using a fresh fine solve on each slice.
            v = copy(u)
            for j in 1:4
                evolve!(v, p, (a.slab_times[j], a.slab_times[j+1]); opts_fine...)
                @test v == a.slab_states[j+1]
            end
            # On this aligned grid the unsplit fine evolution also agrees.
            v = copy(u)
            evolve!(v, p, 1; opts_fine...)
            @test norm(v - a.state, Inf) < 1e-13
        end
        r = parareal!([1.0], nonlinear, 1; coarse = ClassicalRK4(), fine = TaylorMethod(),
                      slices = 4, tol = 1e-12)
        @test r.converged && r.iterations < 4
        @test all(diff(r.residuals) .<= 0)
        @test abs(r.state[1] - 0.5) < 1e-13
        partial = Parareal(ClassicalRK4(), LawsonDP54(); slices = 6, iterations = 1,
                           fine_rtol = 1e-12, coarse_step = 0.1)
        @test !parareal!([1.0], nonlinear, 1, partial).converged
        @test parareal!([1.0], nonlinear, 0, partial).iterations == 0
        @test_throws ArgumentError Parareal(SDC(), SDC(); slices = 0)
        @test_throws ArgumentError Parareal(SDC(), SDC(); slices = 2, iterations = 3)
        @test_throws ArgumentError Parareal(SDC(), ClassicalRK4(); slices = 2, fine_rtol = 1e-5)
        @test_throws ArgumentError Parareal(SDC(), SDC(); slices = 2, fine_step = 0.1, fine_rtol = 1e-5)
        @test_throws ArgumentError evolve!([1.0], nonlinear, 1; method = partial, step = 1/4)
    end

    @testset "ParaExp superposition and deterministic summation" begin
        # The two fields of a forced oscillator solve x′ = y + 1, y′ = −x.
        pair = SemilinearProblem(PairLinear(0, 1, -1, 0)) do r, u, t
            fill!(r[1], 1)
            fill!(r[2], 0)
        end
        heat = SemilinearProblem((r, u, t) -> (r .= t), DiagonalLinear(-1))
        dense = SemilinearProblem(MatrixLinear([-2.0 1; 1 -2])) do r, u, t
            r[1] = t + 1
            r[2] = t + 1
        end
        for (p, u, method, exact) in (
            (heat, [1.0], ETDRK4(), t -> [t - 1 + 2exp(-t)]),
            (pair, ([0.0], [0.0]), LawsonRK4(), t -> ([sin(t)], [cos(t) - 1])),
            (dense, [1.0, -1.0], ClassicalRK4(), t -> [t + exp(-3t), t - exp(-3t)]))
            opts = (; slices = 4, substeps = 32)
            a = paraexp!(deepcopy(u), p, 1; integrator = method, opts...)
            b = evolve!(deepcopy(u), p, (0, 1); method = ParaExp(method; opts..., parallel = true))
            @test a isa ParaExpResult
            @test a.slices == 4 && a.time == 1
            @test a.evaluations == b.evaluations > 0
            @test a.slab_states == b.slab_states && a.state == b.state
            @test a.slab_states[end] == a.state
            for (time, actual) in zip(a.slab_times, a.slab_states)
                for (x, y) in zip(components(actual), components(exact(time)))
                    @test norm(x - y, Inf) < 1e-10
                end
            end
        end
        # Backward integration from a nonzero time, g(t) = t, u(t) = t − 1.
        m = ParaExp(ETDRK4(); slices = 3)
        @test paraexp!([1.0], heat, -1, m; start_time = 2).state[1] ≈ 0 atol = 1e-13
        @test paraexp!([1.0], heat, 0, m).evaluations == 0
        @test_throws ArgumentError paraexp!([0.0], split, 1, m)
        @test_throws ArgumentError paraexp!([1.0], SemilinearProblem(zero_rate!), 1, m)
        @test_throws ArgumentError ParaExp(ETDRK4(); slices = 0)
        @test_throws ArgumentError ParaExp(ETDRK4(); slices = 1, substeps = -1)
        # The dense exponential must also work outside BLAS arithmetic.
        p = SemilinearProblem(zero_rate!, MatrixLinear(BigFloat[0 1; -1 0]))
        r = paraexp!(BigFloat[1, 0], p, 1, ParaExp(ClassicalRK4(); slices = 2, substeps = 1))
        @test norm(r.state - [cos(BigFloat(1)), -sin(BigFloat(1))], Inf) < 64eps(BigFloat)
        # Compare dense and diagonal implementations of each forced formula
        # with a zero eigenvalue and a non-polynomial forcing.
        force! = (r, u, t) -> (r[1] = sin(t); r[2] = cos(t))
        d = SemilinearProblem(force!, DiagonalLinear([-4.0, 0.0]))
        a = SemilinearProblem(force!, MatrixLinear([-4.0 0; 0 0]))
        for integrator in (LawsonRK4(), ETDRK4())
            config = ParaExp(integrator; slices = 4, substeps = 8)
            diagonal = paraexp!([1.0, 0.0], d, 1, config)
            matrix = paraexp!([1.0, 0.0], a, 1, config)
            @test matrix.state ≈ diagonal.state atol = 2e-14
            @test all(isapprox.(matrix.slab_states, diagonal.slab_states; atol = 2e-14))
            fine = paraexp!([1.0, 0.0], a, 1, ParaExp(integrator; slices = 4, substeps = 128))
            @test norm(fine.state - [(18exp(-4)+4sin(1)-cos(1))/17, sin(1)], Inf) < 1e-10
        end
    end
end

parallel_checks()

# Laguerre stability for every real frequency. Multiplication of the
# degree-n step by (1 − γ z)ⁿ gives the Taylor truncation of
# exp(z) (1 − γ z)ⁿ, with coefficients Pⱼ. Its leading coefficient
# Pₙ = (−γ)ⁿ Lₙ(1/γ) is zero at each filter considered here.
function numerator_coefficient(n, j, g)
    sum(binomial(n, k) * (-g)^k / factorial(j-k) for k in 0:j)
end

function filter_intervals(n)
    # Floating point supplies guesses only. Disjoint rational brackets
    # with opposite signs account for all n roots of the degree-n Pₙ.
    scale = big(10)^12
    centers = [round(BigInt, scale / x) for x in W.laguerre_zeros(Float64, n)]
    intervals = [((c - 10)//scale, (c + 10)//scale) for c in centers]
    for (j, (a, b)) in enumerate(intervals)
        @test 0 < a < b
        @test numerator_coefficient(n, n, a) * numerator_coefficient(n, n, b) < 0
        j == 1 || @test b < intervals[j-1][1]
    end
    intervals
end

# Bound each monomial at the endpoints of a positive rational interval.
function coefficient_bounds(n, j, a, b)
    lower = upper = zero(a)
    for k in 0:j
        c = binomial(n, k) * (-1)^k // factorial(j-k)
        x, y = c*a^k, c*b^k
        lower += min(x, y)
        upper += max(x, y)
    end
    lower, upper
end

function imaginary_axis_check(n, a, b)
    # In (1 + γ² y²)ⁿ − |P(iy)|² the terms through degree n
    # cancel identically by order n. Bound every higher coefficient
    # from below. Positivity and a positive real pole give A-stability.
    coefficients = [coefficient_bounds(n, j, a, b) for j in 0:n-1]
    for k in n÷2+1:n
        lower = binomial(n, k) * a^(2k)
        for j in 0:n-1
            i = 2k - j
            0 <= i < n || continue
            lower -= maximum((-1)^(j+k) * u * v for u in coefficients[i+1], v in coefficients[j+1])
        end
        @test lower > 0
    end
end

function amplification(m, z)
    v = ones(ComplexF64, length(z))
    p = SemilinearProblem(zero_rate!, DiagonalLinear(z))
    s = TimeStepper(p, v; method = m)
    step!(v, s, 1)
    v, s.kernel.gamma
end

@testset "Laguerre filters and stiff decay" begin
    @test_throws ArgumentError LaguerreStep(0)
    @test_throws ArgumentError LaguerreStep(7)
    @test_throws ArgumentError LaguerreStep(3; gamma = -1)
    @test_throws ArgumentError LaguerreStep(3; sweeps = -1)
    @test_throws ArgumentError LaguerreStep(3; tol = Inf)
    @test method_order(LaguerreStep(7; gamma = 1//3)) == 7
    @test_throws ArgumentError evolve!([1.0], split, 1; method = LaguerreStep(1))
    @test_throws ArgumentError evolve!([1.0], split, 1; method = LaguerreStep(sweeps = 0), step = 1/8)
    for n in 1:6
        m = LaguerreStep(n; sweeps = 0)
        @test method_order(m) == n
        @test has_error_estimate(m) == (n >= 2)
        # Check the actual solver, including the nearly undamped band.
        z = [im .* range(-5, 5; length = 1001); im .* (10 .^ range(-8, 8; length = 601)); -1e12]
        values, gamma = amplification(m, z)
        @test maximum(abs, values[1:end-1]) <= 1 + 1e-14
        @test abs(last(values)) < 1e-10
        a, b = filter_intervals(n)[(1, 2, 2, 2, 3, 3)[n]]
        @test a < gamma < b
        imaginary_axis_check(n, a, b)
        if n > 1
            x = [1.0]
            s = TimeStepper(split, x; method = LaguerreStep(n))
            @test adaptive_step!(x, s, 0.01; rtol = 1e-5).error <= 1
        end
    end
    # Causley et al. (2016), Table 1, use the smallest zero of L₃,
    # hence the largest γ. Both outer roots fail at y = 1/5.
    roots = W.laguerre_zeros(Float64, 3)
    for j in (1, 3)
        y, _ = amplification(LaguerreStep(3; gamma = inv(roots[j])), [im/5])
        @test abs(only(y)) > 1
    end
    # Projection is over the weighted half-line. A callback restricted
    # to the step must fail explicitly, even with finite initial data.
    short = SemilinearProblem((r, u, t) -> fill!(r, t > 1 ? NaN : 1))
    @test_throws DomainError evolve!([0.0], short, 1; method = LaguerreStep(), step = 1)
end

function burgers!(r, u, t)
    r[1] = (u[3]^2 - u[2]^2)/4
    r[2] = (u[1]^2 - u[3]^2)/4
    r[3] = (u[2]^2 - u[1]^2)/4
end

@testset "Laguerre convergence including a moving stiff equilibrium" begin
    setprecision(288) do
        t = BigFloat(1)/4
        transient = SemilinearProblem(zero_rate!, DiagonalLinear(-10^6))
        # On a three-point periodic grid, the centered viscous Burgers
        # equation leaves (w,0,−w) invariant, with w′ = −3w + w²/4.
        burgers = SemilinearProblem(burgers!, MatrixLinear([-2 1 1; 1 -2 1; 1 1 -2]))
        w = 12/(1 + 11exp(3t))
        # A spatially uniform Fisher–KPP solution has u′ = u − u².
        fisher = SemilinearProblem(decay!, DiagonalLinear(1))
        trig = SemilinearProblem((r, u, t) -> (r .= sin.(u)))
        forcing = SemilinearProblem((r, u, t) -> fill!(r, 10^6*cos(t) - sin(t)), DiagonalLinear(-10^6))
        for order in 1:6
            m = LaguerreStep(order)
            for (p, initial, duration, exact) in (
                (transient, BigFloat[1], BigFloat(2)/10^6, [exp(BigFloat(-2))]),
                (burgers, BigFloat[1, 0, -1], t, [w, zero(w), -w]),
                (fisher, BigFloat[1//4], t, [inv(1 + 3exp(-t))]))
                observed = slopes(p, m, initial, duration, exact, (32, 64, 128))
                @test abs(observed[1] - order) < 0.15
                @test abs(observed[2] - order) < 0.08
            end
            observed = slopes(trig, m, BigFloat[1//2], t, [2atan(exp(t)*tan(t))], (64, 128, 256))
            @test abs(observed[1] - order) < 0.25
            @test abs(observed[2] - order) < 0.16
            # Even on the finest grid the product |λh| exceeds 1900.
            # For these particular data the endpoint gains one power.
            stiff = slopes(forcing, m, BigFloat[1], t, [cos(t)], (32, 64, 128))
            @test minimum(stiff) > order - 0.05
            @test maximum(abs.(stiff .- (order + 1))) < 0.05
        end
    end
end

end
