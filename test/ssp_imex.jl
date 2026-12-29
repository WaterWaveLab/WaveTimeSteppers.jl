# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module SSPIMEXTests

using Test, LinearAlgebra, DoubleFloats, WaveTimeSteppers
using Random: Xoshiro
using WaveTimeSteppers: SSPMethod, SSPRK22, SSPRK33, SSPRK43, SSPRK104,
    ImplicitMidpoint, IMEXMethod, IMEXEuler, IMEXARS222, IMEXARS232, IMEXARS233,
    IMEXARS343, IMEXARS443, IMEXCNAB, IMEXSBDF

const W = WaveTimeSteppers
const SSP = (SSPRK22(), SSPRK33(), SSPRK43(), SSPRK104())
const ARS = (IMEXEuler(), IMEXARS222(), IMEXARS232(), IMEXARS233(), IMEXARS343(), IMEXARS443())
const MULTI = (IMEXCNAB(), IMEXSBDF.(1:4)...)
const METHODS = (SSP..., ImplicitMidpoint(), ARS..., MULTI...)
const TYPES = (Float32, Float64, Double64, BigFloat)

zero_rate!(r, u, t) = fill!(r, 0)
function advance(u, p, method, h, n)
    s = TimeStepper(p, u; method)
    for _ in 1:n
        step!(u, s, h)
    end
    return u
end

@testset "Fixed-step methods and ARS order conditions" begin
    @test method_order.(METHODS) == (2, 3, 3, 4, 2, 1, 2, 2, 3, 3, 3, 2, 1, 2, 3, 4)
    @test all(m -> !has_error_estimate(m), METHODS)
    @test all(m -> m isa SSPMethod, SSP)
    @test all(m -> m isa IMEXMethod, (ARS..., MULTI...))
    # Include the zero initial node in both tables. All four coloured
    # chains of length three have weight 1/6 when the nodes coincide.
    setprecision(BigFloat, 384) do
        T = BigFloat
        tol = 100eps(T)
        for method in ARS
            nodes, A, E = W.ars_table(T, method)
            n = length(nodes)
            c = [zero(T); nodes]
            Ai, Ae = zeros(T, n+1, n+1), zeros(T, n+1, n+1)
            Ai[2:end, 2:end] = A
            Ae[2:end, 1:end-1] = E
            bi = method isa IMEXARS233 ? T[0, 1//2, 1//2] : Ai[end, :]
            be = method isa Union{IMEXARS232,IMEXARS233,IMEXARS343} ? bi : Ae[end, :]
            @test all(==(A[1,1]), diag(A))
            @test istril(A) && istril(E)
            for B in (Ai, Ae)
                @test norm(B * ones(T, n+1) - c) < tol
                for b in (bi, be)
                    @test abs(sum(b) - 1) < tol
                    if method_order(method) >= 2
                        @test abs(dot(b, c) - T(1)/2) < tol
                    end
                    if method_order(method) == 3
                        @test abs(dot(b, c.^2) - T(1)/3) < tol
                        @test abs(dot(b, B*c) - T(1)/6) < tol
                    end
                end
            end
            if method isa IMEXARS343
                γ = A[1,1]
                @test abs(6γ^3 - 18γ^2 + 9γ - 1) < tol
                @test 0.43 < γ < 0.44
                @test E[3,2] == E[3,3]
                @test abs(dot(be, Ae*Ae*c) - T(1)/24) < tol
            elseif method isa IMEXARS232
                @test abs(dot(be, Ae*c) - T(1)/6) < tol
            end
        end
    end
end

# The exact solution exp(−2t) follows from substituting it in
# u′ = −λu + (λ−2)u + (u−exp(−2t))u/4. For λ = 1 the two Euler
# errors cancel to leading order, so use λ = 3 for order one.
function nonlinear_error(T, method, n)
    λ = method_order(method) == 1 ? T(3) : one(T)
    f!(r, u, t) = (r .= (λ-2) .* u .+ (u .- exp(-2T(t))) .* u ./ 4)
    p = SemilinearProblem(f!, DiagonalLinear(-λ))
    u = advance(T[1], p, method, one(T)/n, n)
    return abs(only(u) - exp(-T(2)))
end

@testset "Nonlinear nonautonomous order in $T" for T in TYPES
    for method in METHODS
        # Single precision reaches roundoff on the ten-stage scheme
        # already at 16 steps. Measure before the plateau.
        n = T === Float32 ? (method isa SSPRK104 ? 4 : 8) : 32
        e = nonlinear_error(T, method, n)
        e2 = nonlinear_error(T, method, 2n)
        p = method_order(method)
        @test typeof(e) === T
        @test abs(log2(e/e2) - p) < (T === Float32 ? 0.26 : 0.13)
        if T !== Float32
            e4 = nonlinear_error(T, method, 4n)
            @test abs(log2(e2/e4) - p) < 0.08
        end
    end
end

# With unit cell width and 0 ⩽ u ⩽ 1 both upwind fluxes have Euler
# bound one. Check the complete periodic variation, including the seam.
variation(u) = sum(abs, diff(u)) + abs(first(u) - last(u))
function flux!(r, u, burgers)
    for i in eachindex(u)
        a, b = u[mod1(i-1, length(u))], u[i]
        r[i] = burgers ? (a^2 - b^2)/2 : a - b
    end
end

@testset "Forward Euler convexity and stage times" begin
    for (m, C, times) in zip(SSP, (1, 1, 2, 6),
            ([0, 1], [0, 1, 1/2], [0, 1/2, 1, 1/2], [0, 1, 2, 3, 4, 2, 3, 4, 5, 6]/6))
        seen = Float64[]
        p = SemilinearProblem((r,u,t) -> (push!(seen, t); fill!(r, 0)))
        advance([1.0], p, m, 1.0, 1)
        @test seen ≈ times
        for burgers in (false, true), h in (C/2, Float64(C))
            u = zeros(64)
            u[2:13] .= 1
            u[39:50] .= 0.25
            mass = sum(u)
            p = SemilinearProblem((r, u, t) -> flux!(r, u, burgers))
            s = TimeStepper(p, u; method = m)
            for _ in 1:12
                tv = variation(u)
                step!(u, s, h)
                @test minimum(u) >= 0
                @test maximum(u) <= 1 + 16eps()
                @test variation(u) <= tv + 64eps()
                @test abs(sum(u) - mass) <= 32eps(mass)
            end
        end
    end
end

@testset "Linear stiff limit and imaginary axis" begin
    p = SemilinearProblem(zero_rate!, DiagonalLinear(-1e6))
    for m in (IMEXEuler(), IMEXARS222(), IMEXARS232(), IMEXARS343(), IMEXARS443(), IMEXSBDF.(1:4)...)
        # Reach the first actual BDF update, then flush the initial
        # value from every stored state. This tests decay, not A-stability.
        k = m isa IMEXSBDF ? m.order : 1
        u = [1.0]
        s = TimeStepper(p, u; method = m)
        for _ in 1:k
            step!(u, s, 1)
            @test abs(only(u)) < 6e-6
        end
        for _ in 1:k
            step!(u, s, 1)
        end
        @test abs(only(u)) < 1e-10
    end
    for ω in (0.0, 1e-8, 0.1, 1, 10, 1000, 1e6)
        pω = SemilinearProblem(zero_rate!, DiagonalLinear(im*ω))
        z = only(advance(ComplexF64[1], pω, IMEXARS233(), 1.0, 1))
        @test abs(z) <= 1 + 8eps()
        ω == 1e6 && @test abs(z - (1 - sqrt(3))) < 5e-6
    end
end

# On a uniform periodic grid the first Fourier mode diagonalizes both
# the three-point diffusion stencil and the centred transport stencil.
# Compare at fixed spatial resolution to isolate the time error.
function grid_error(method, steps, speed)
    n, ν, θ = 24, 1/16, 2π/24
    A = zeros(n, n)
    for i in 1:n
        A[i,i] = -2ν*n^2
        A[i,mod1(i-1,n)] = A[i,mod1(i+1,n)] = ν*n^2
    end
    function transport!(r, u, t)
        for i in 1:n
            r[i] = (speed*n/2) * (u[mod1(i-1,n)] - u[mod1(i+1,n)])
        end
    end
    p = SemilinearProblem(transport!, MatrixLinear(A))
    wave = cis.(θ .* (0:n-1))
    λ = -4ν*n^2*sin(θ/2)^2 - im*speed*n*sin(θ)
    u = advance(copy(wave), p, method, 0.5/steps, steps)
    return norm(u .- exp(λ/2) .* wave) / norm(wave)
end

# The linearized KdV mode uₜ + uₓ + uₓₓₓ = 0 has frequency k − k³.
# Treat dispersion implicitly and transport explicitly as in Hunter,
# Sun and Xing (2024), pp. 661–664. Here space is Fourier exact.
function kdv_error(method, n)
    k = 4
    p = SemilinearProblem((r, u, t) -> (r .= (-im*k) .* u), DiagonalLinear(im*k^3))
    u = advance(ComplexF64[1], p, method, 1/(8n), n)
    return abs(only(u) - cis((k^3-k)/8))
end

@testset "Heat, transport and dispersion" begin
    for method in (ARS..., MULTI..., ImplicitMidpoint())
        for speed in (0.0, 0.5)
            a, b = grid_error(method, 64, speed), grid_error(method, 128, speed)
            @test abs(log2(a/b) - method_order(method)) < 0.16
        end
        a, b = kdv_error(method, 128), kdv_error(method, 256)
        @test abs(log2(a/b) - method_order(method)) < 0.14
    end
end

@testset "Coupled water waves, a passive field and operator solves" begin
    # With gravity 2 and surface multiplier 1/2 the angular frequency is 1.
    pair = PairLinear(0, 1/2, -2, 0)
    function still!(r, u, t)
        fill!(r.η, 0)
        fill!(r.ψ, 0)
        fill!(r.tracer, 1)
    end
    wave = SemilinearProblem(still!, pair)
    d = [-1.0, -4.0]
    op = OperatorLinear((r, u) -> (r .= d .* u),
                        (out, rhs, α) -> (out .= rhs ./ (1 .- α .* d)))
    source!(r, u, t) = (r .= t .+ u ./ 10)
    for method in METHODS
        u = (η = [1.0], ψ = [0.0], tracer = [0.0])
        advance(u, wave, method, 1/64, 64)
        @test abs(only(u.η) - cos(1)) < 2/64^method_order(method)
        @test abs(only(u.ψ) + 2sin(1)) < 4/64^method_order(method)
        @test only(u.tracer) ≈ 1
        coarse = (η = [1.0], ψ = [0.0], tracer = [0.0])
        advance(coarse, wave, method, 1/32, 32)
        err(w) = hypot(only(w.η) - cos(1), only(w.ψ)/2 + sin(1))
        @test abs(log2(err(coarse) / err(u)) - method_order(method)) < 0.15
        reference = advance([1.0, 0.5], SemilinearProblem(source!, DiagonalLinear(d)), method, 1/16, 16)
        for L in (op, MatrixLinear(diagm(d)))
            result = advance([1.0, 0.5], SemilinearProblem(source!, L), method, 1/16, 16)
            @test result ≈ reference atol = 100eps() rtol = 100eps()
        end
    end
    for method in ARS
        u = [1.0, 0.0]
        p = SemilinearProblem(zero_rate!, MatrixLinear([-20.0 1.0; 1.0 -4.0]))
        s = TimeStepper(p, u; method)
        step!(u, s, 0.125)
        factor = s.kernel.cache.factor
        @test s.kernel.cache.valid
        interpolate!(similar(u), s, 0.0625)
        @test factor === s.kernel.cache.factor
        step!(u, s, 0.125)
        @test factor === s.kernel.cache.factor
        step!(u, s, 0.0625)
        @test factor !== s.kernel.cache.factor
    end
end

struct UnsupportedProblem <: AbstractTimeProblem end

@testset "Midpoint invariants and reversibility in $T" for T in TYPES
    # This top has two independent quadratic integrals.
    function top!(r, u, t)
        r[1] = u[2]*u[3]
        r[2] = -2u[3]*u[1]
        r[3] = u[1]*u[2]
    end
    m = ImplicitMidpoint()
    u = T[1, 1//2, 1//4]
    before = copy(u)
    s = TimeStepper(SemilinearProblem(top!), u; method = m)
    @test s.kernel.tol == 16eps(T)
    step!(u, s, T(1)/8)
    @test abs(sum(abs2, u) - sum(abs2, before)) <= 64eps(T)
    @test abs(u[1]^2 - u[3]^2 - (before[1]^2 - before[3]^2)) <= 64eps(T)
    step!(u, s, -T(1)/8)
    @test maximum(abs, u-before) <= 128eps(T)
    @test iszero(current_time(s))

    # Real differentiation of the complex nonlinear term must include
    # the conjugate. This also tests the two real coordinates per mode.
    p = SemilinearProblem((r,u,t) -> (r .= im .* abs2.(u) .* u), DiagonalLinear(-2im))
    for method in (m, ImplicitMidpoint(solver = :newton))
        z = Complex{T}[1]
        sc = TimeStepper(p, z; method)
        step!(z, sc, T(1)/8)
        @test abs(abs2(only(z)) - 1) <= 64eps(T)
        step!(z, sc, -T(1)/8)
        @test abs(only(z) - 1) <= 128eps(T)
    end
    # A large imaginary linear rate is removed by one shifted solve.
    z = Complex{T}[1]
    ω = T(10)^6
    spin = SemilinearProblem(zero_rate!, DiagonalLinear(im*ω))
    advance(z, spin, ImplicitMidpoint(solver = :fixedpoint, maxiter = 1), one(T), 1)
    @test abs(only(z) - (2+im*ω)/(2-im*ω)) < 16eps(T)
end

function stiff_rate!(r, u, t)
    r[1] = -8u[1] + 3u[2] + t
    r[2] = -u[1] - 6u[2] - 2t
end
function stiff_dense!(J, u, t)
    J[1,1], J[1,2] = -8, 3
    J[2,1], J[2,2] = -1, -6
end
function stiff_action!(out, v, u, t)
    out[1] = -8v[1] + 3v[2]
    out[2] = -v[1] - 6v[2]
end

@testset "Newton corrections, preconditioning and failed trials" begin
    for T in TYPES
        p = SemilinearProblem(stiff_rate!, DiagonalLinear(T[-2,-1]))
        A = T[-10 3; -1 -7]
        u = T[1, 2]
        ref = (I - A/2) \ ((I + A/2)*u + T[1//2, -1])
        for m in (ImplicitMidpoint(), ImplicitMidpoint(solver = :newton),
                  ImplicitMidpoint(jacobian = stiff_dense!), ImplicitMidpoint(jacobian = stiff_action!))
            s = TimeStepper(p, u; method = m)
            result = step!(copy(u), s, 1)
            @test maximum(abs, result-ref) < 128eps(T)
            @test s.kernel.newton !== nothing
        end
        s = TimeStepper(p, u; method = ImplicitMidpoint(solver = :fixedpoint, maxiter = 3))
        @test_throws DomainError step!(u, s, 1)
        @test u == T[1, 2] && current_time(s) == 0
        @test all(isfinite, step!(u, s, eps(T)))
    end
    # Force a row exchange in the dense Newton solve.
    p = SemilinearProblem((r, u, t) -> (r[1] = 2u[1]+2u[2]; r[2] = 2u[1]))
    @test advance([1.0, 0.0], p, ImplicitMidpoint(solver = :newton), 1.0, 1) ≈ [-3.0, -2.0]
    # The large-system path differentiates in Krylov directions only.
    p = SemilinearProblem((r, u, t) -> (r .= -6 .* u))
    u = ones(257)
    s = TimeStepper(p, u; method = ImplicitMidpoint())
    step!(u, s, 1.0)
    @test maximum(abs, u .+ 0.5) < 128eps()
    @test size(s.kernel.newton.matrix, 2) < length(u)
    @test_throws DomainError advance([1.0], SemilinearProblem((r,u,t) -> (r .= 2 .* u)),
                                     ImplicitMidpoint(solver = :newton), 1.0, 1)
end

@testset "Save times, interpolation, pause and resume" begin
    p = SemilinearProblem((r, u, t) -> (r .= t .+ u.^2 ./ 4), DiagonalLinear(-2.0))
    times = [0.0, 1/32, 1/8, 15/32, 1.0]
    for method in METHODS
        u = [0.5]
        run = evolve!(u, p, 1.0; method, step = 1/16, saveat = times)
        @test run.sample_times == times
        @test run.samples[2] == advance([0.5], p, method, 1/32, 1)
        @test u == advance([0.5], p, method, 1/16, 16)
        @test run.restart isa EvolutionRestart
        @test run.stepper.rotation === nothing
        @test W.error_order(run.stepper.kernel) == 0
        @test W.method_order(run.stepper.kernel) == method_order(method)
        for stop in (1, 7)
            v = [0.5]
            first = evolve!(v, p, 1.0; method, step = 1/16, saveat = times, stop_after = stop)
            second = evolve!(v, p, first.restart)
            @test isequal(u, v)
            @test isequal(run.samples, vcat(first.samples, second.samples))
            @test second.accepted + first.accepted == run.accepted
        end
        s = run.stepper
        inside = interpolate!(similar(u), s, 31/32)
        fresh = TimeStepper(p, s.left; method, start_time = 15/16)
        @test inside == step!(copy(s.left), fresh, 1/32)
        @test current_time(s) == 1
        @test step!(u, s, 1/16) == advance([0.5], p, method, 1/16, 17)
    end
end

@testset "Discard stale multistep data and isolate checkpoint storage" begin
    rate!(r, u, t) = (r .= t .+ u.^2 ./ 4)
    p = SemilinearProblem(rate!, DiagonalLinear(-2.0))
    for m in MULTI
        for change in (:step, :direction, :state, :forget)
            u = [0.5]
            s = TimeStepper(p, u; method = m)
            for _ in 1:6
                step!(u, s, 1/16)
            end
            h = change === :step ? 1/32 : change === :direction ? -1/16 : 1/16
            change === :state && (u[1] += 0.25)
            change === :forget && W.forget!(s.kernel)
            v = copy(u)
            fresh = TimeStepper(p, v; method = m, start_time = current_time(s))
            for _ in 1:5
                @test step!(u, s, h) == step!(v, fresh, h)
            end
        end
        u = [0.5]
        paused = evolve!(u, p, 1.0; method = m, step = 1/16, stop_after = 6)
        for a in paused.stepper.kernel.states
            fill!(a, NaN)
        end
        for r in paused.stepper.kernel.rates
            fill!(r, NaN)
        end
        evolve!(u, p, paused.restart)
        @test u == advance([0.5], p, m, 1/16, 16)
        @test_throws ArgumentError Relaxation(m)
        noisy = SemilinearProblem(rate!; noise = WhiteNoise(1.0))
        @test_throws ArgumentError TimeStepper(noisy, [0.5]; method = m)
    end
end

@testset "Physical relaxation and input checks" begin
    p = SemilinearProblem((r, u, t) -> (r .= (im/2) .* u), DiagonalLinear(im/2);
                           energy = u -> sum(abs2, u))
    for m in (SSP..., ImplicitMidpoint(), ARS...)
        z = ComplexF64[1]
        s = TimeStepper(p, z; method = Relaxation(m))
        for _ in 1:12
            step!(z, s, 0.125)
        end
        @test abs(abs2(only(z)) - 1) <= 32eps()
        @test current_time(s) > 1
        noisy = SemilinearProblem(zero_rate!, DiagonalLinear(-1.0); noise = WhiteNoise(0.5))
        y = [0.0]
        sn = TimeStepper(noisy, y; method = m, rng = Xoshiro(77))
        step!(y, sn, 0.1)
        @test isfinite(only(y)) && !iszero(only(y))
    end
    for k in (-1, 0, 5, false, 1.5)
        @test_throws ArgumentError IMEXSBDF(k)
    end
    for tol in (0, -1, Inf, NaN, :loose)
        @test_throws ArgumentError ImplicitMidpoint(; tol)
    end
    for maxiter in (0, -1, 0.5)
        @test_throws ArgumentError ImplicitMidpoint(; maxiter)
    end
    @test_throws ArgumentError ImplicitMidpoint(solver = :implicit)
    @test_throws ArgumentError ImplicitMidpoint(solver = :fixedpoint, jacobian = stiff_action!)
    @test_throws ArgumentError TimeStepper(p, ComplexF64[1]; method = ImplicitMidpoint(jacobian = sin))
    @test_throws ArgumentError TimeStepper(p, ComplexF32[1]; method = ImplicitMidpoint(tol = 1e-100))
    for m in (SSPRK33(), ImplicitMidpoint(), IMEXARS222(), IMEXSBDF(4))
        u = [1.0, 2.0]
        @test_throws ArgumentError TimeStepper(UnsupportedProblem(), u; method = m)
        s = TimeStepper(SemilinearProblem(zero_rate!), u; method = m)
        @test_throws ArgumentError adaptive_step!(u, s, 0.1)
        bad = SemilinearProblem((r, u, t) -> (r[1] = 0))
        @test_throws ArgumentError step!(u, TimeStepper(bad, u; method = m), 0.1)
    end
    @test_throws DomainError advance([1.0], SemilinearProblem(zero_rate!, DiagonalLinear(1)), IMEXEuler(), 1.0, 1)
end

function steady_bytes(method, p)
    u = [1.0, 0.5]
    s = TimeStepper(p, u; method)
    for _ in 1:8
        step!(u, s, 1/64)
    end
    return @allocated for _ in 1:4
        step!(u, s, 1/64)
    end
end

@testset "Float64 storage is reused" begin
    op = OperatorLinear((r, u) -> (r .= .-u),
                        (out, rhs, α) -> (out .= rhs ./ (1+α)))
    for L in (DiagonalLinear(-1.0), MatrixLinear([-1.0 1.0; 0.0 -2.0]), op)
        p = SemilinearProblem(zero_rate!, L)
        for method in METHODS
            @test steady_bytes(method, p) == 0
        end
    end
    p = SemilinearProblem(stiff_rate!, DiagonalLinear(-1))
    for method in (ImplicitMidpoint(solver = :newton), ImplicitMidpoint(jacobian = stiff_dense!),
                   ImplicitMidpoint(jacobian = stiff_action!))
        @test steady_bytes(method, p) == 0
    end
end

end
