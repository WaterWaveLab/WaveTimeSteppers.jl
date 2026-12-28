# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The same code in every precision, without memory requests during the steps.

module PrecisionTests

using Test, DoubleFloats, WaveTimeSteppers

const METHODS = [LawsonRK4(), LawsonRK43(), LawsonBS32(), LawsonCashKarp54(), LawsonDP54(), LawsonTsit54(), LawsonVerner.(6:9)...,
    LawsonAdamsBashforth(4), ClassicalRK4(), ETDHeun21(), ETDRK4(), ETDRK43(), DingKang43(), Krogstad4(), Krogstad43(), HochbruckOstermann4(), ETDRK54(), ETDRK54FSAL(), ModifiedLawson(LawsonDP54(), 2),
    GeneralizedLawson(LawsonDP54(), 2), OptimizedLawson(LawsonDP54())]

# The wave exp(i(kx − ωt)) of i u_t = |k| u + |u|² u is u = A exp(−i(|k| + A²)t) in each entry.
rotation(T) = SemilinearProblem((rate, u, t) -> (rate .= complex(zero(T), -one(T)) .* abs2.(u) .* u), DiagonalLinear(Complex{T}[0, -im, -2im]))
amplitudes(T) = Complex{T}[1, T(1)/2, T(1)/4]
exact(T, t) = amplitudes(T) .* cis.(-(T[0, 1, 2] .+ abs2.(amplitudes(T))) .* t)

@testset "the endpoint and fifth-order pairs in the precision of the state" begin
    for method in (DingKang43(), ETDRK54(), ETDRK54FSAL()), T in (Float32, Float64, Double64, BigFloat)
        u = amplitudes(T)
        run = evolve!(u, rotation(T), one(T); method, rtol = T(1) / 10^5)
        @test eltype(run.stepper.estimate) === Complex{T}
        @test maximum(abs, u .- exact(T, one(T))) < T(1) / 10^4
    end
    # On a constant force the factored defects of both 5(4) pairs vanish identically, even in single precision.
    for method in (ETDRK54(), ETDRK54FSAL()), λ in (ComplexF32[0], ComplexF32[1f-5], ComplexF32[1f-4 * im], ComplexF32[-10f0 + 25f0*im])
        prob = SemilinearProblem((r, u, t) -> fill!(r, 1f0 + 2f0 * im), DiagonalLinear(λ))
        u = ComplexF32[1]
        s = TimeStepper(prob, u; method)
        adaptive_step!(u, s, 0.25f0; rtol = 1f0, atol = 1f0)
        @test iszero(s.estimate[1])
    end
end

@testset "the error falls as the arithmetic improves" begin
    for method in (LawsonVerner(9), LawsonTsit54())
        single, double, quadruple, reference = map((Float32, Float64, Double64, BigFloat)) do T
            u = amplitudes(T)
            evolve!(u, rotation(T), one(T); method, step = T(1) / 64)
            @test eltype(u) === Complex{T}
            Float64(maximum(abs, u .- exact(T, one(T))))
        end
        @test single < 1e-6                                     # rounding errors, eight steps of 1.2e-7
        @test quadruple ≈ reference rtol = 1e-6                 # the error of the method, no longer of the arithmetic
        @test abs(double - reference) < 1e-14
        @test reference < (method_order(method) == 9 ? 1e-20 : 1e-12)
    end
    u = amplitudes(BigFloat)
    evolve!(u, rotation(BigFloat), 1; method = LawsonVerner(9), rtol = big"1e-30")
    @test maximum(abs, u .- exact(BigFloat, 1)) < 1e-28
end

@testset "The four and five functions together near the switch and a zero of φ₁" begin
    for T in (Float32, Float64, Double64, BigFloat)
        for z in (T(-1.375), T(1.375)*im, complex(T(-1), T(1)), T(2π)*im)
            values = WaveTimeSteppers.phi_values(z)
            values5 = WaveTimeSteppers.phi_values5(z)
            @test values isa NTuple{4,typeof(z)}
            @test values5 isa NTuple{5,typeof(z)}
            exact = setprecision(BigFloat, 512) do
                ntuple(i -> phi(i - 1, Complex{BigFloat}(z)), 5)
            end
            # Allow rounding in the exponential, the series and four recurrences.
            @test all(abs.(values .- exact[1:4]) .<= 8eps(T) .* abs.(exact[1:4]))
            @test all(abs.(values5 .- exact) .<= 8eps(T) .* abs.(exact))
            w = WaveTimeSteppers.DefectW()(z)
            @test abs(w - (3exact[4] - exact[3])) <= 32eps(T) * abs(3exact[4] - exact[3])
        end
    end
end

@testset "the small field of a strongly damped pair" begin
    zero_rate!(r, u, t) = foreach(x -> fill!(x, 0), r)
    decay = SemilinearProblem(zero_rate!, PairLinear(-1e-10, 0, 0, -50))
    for method in (LawsonRK4(), ETDRK4())
        u = ([0.0], [1.0])
        step!(u, TimeStepper(decay, u; method), 1.0)
        @test iszero(u[1][1])
        @test u[2][1] ≈ exp(-50) rtol = 8eps(Float64)
    end
    tank = SemilinearProblem(PairLinear(0, 1, -1, -1f6)) do r, u, t
        r[1] .= 0
        r[2] .= cos(Float32(t))
    end
    v = (zeros(Float32, 1), zeros(Float32, 1))
    run = evolve!(v, tank, 1f0; method = ETDRK4(), step = 0.1f0)
    @test run.accepted == 10
    # A particular solution of x″ + γx′ + x = cos(t) is sin(t)/γ.
    # Subtract the free response to the initial velocity 1/γ.
    γ = 1e6
    μ = -(γ + sqrt(γ^2 - 4)) / 2
    λ = 1 / μ
    exact = (cos(1) - (λ*exp(λ) - μ*exp(μ)) / (λ - μ)) / γ
    @test v[2][1] ≈ exact rtol = 10eps(Float32)
end

# The memory requested by the calls themselves. The first run compiles, and the second may count the result of the last call.
function bytes(call!::F, n, arguments::Vararg{Any,N}) where {F,N}
    repeated!(m) = (for i in 1:m; call!(i, arguments...); end)
    repeated!(n)
    return (@allocated repeated!(2n)) - (@allocated repeated!(n))
end

@testset "a changed step reuses storage for separated eigenvalues" begin
    for T in (Float64, ComplexF64), method in (LawsonDP54(), ETDRK43(), DingKang43(), ETDRK54(), ETDRK54FSAL())
        L = PairLinear(T(0), T(1), T(-1), T(-1e8))
        p = SemilinearProblem((rate, u, t) -> foreach(x -> fill!(x, 0), rate), L)
        stepper = TimeStepper(p, (zeros(T, 2), zeros(T, 2)); method)
        @test bytes((i, s) -> WaveTimeSteppers.prepare!(s.kernel, s.problem.linear, i / 10), 3, stepper) == 0
    end
end

# Equal steps, then steps of two lengths, each of which prepares the functions of the linear part, then steps by a tolerance.
function allocations(problem, u, method)
    stepper = TimeStepper(problem, u; method)
    equal = bytes((i, u, s) -> step!(u, s, 0.01), 6, u, stepper)
    varied = bytes((i, u, s) -> step!(u, s, isodd(i) ? 0.009 : 0.01), 6, u, stepper)
    WaveTimeSteppers.error_order(stepper.kernel) == 0 && return equal, varied, 0
    return equal, varied, bytes((i, u, s) -> adaptive_step!(u, s, 0.01; atol = 1e-8, rtol = 1e-6), 6, u, stepper)
end

@testset "no memory is requested by a step" begin
    for method in [METHODS; Relaxation(LawsonDP54())]
        scalar = SemilinearProblem((rate, u, t) -> (rate .= .-im .* abs2.(u) .* u), DiagonalLinear([0.0im, -1im, -2im]); energy = u -> sum(abs2, u))
        @test allocations(scalar, ones(ComplexF64, 3), method) == (0, 0, 0)
        method isa OptimizedLawson && continue
        water = SemilinearProblem((rate, u, t) -> (rate[1] .= u[1] .* u[2]; rate[2] .= .-u[2] .* u[2] ./ 2), PairLinear(0, [0.0, 1.0, 2.0], -9.81, 0);
                                  energy = u -> sum(abs2, u[1]) + sum(abs2, u[2]))
        method isa Relaxation || @test allocations(water, ([0.0, 0.1, 0.05], [0.0, 0.0, 0.1]), method) == (0, 0, 0)
    end
end

@testset "a fast wave turns more than once in every adaptive step" begin
    for T in (Float32, Float64), method in (ETDRK43(), DingKang43(), Krogstad43())
        ω, h = T(2048), T(1)/128
        diagonal = SemilinearProblem((r, u, t) -> fill!(r, 0), DiagonalLinear(Complex{T}[0, im*ω]))
        pair = SemilinearProblem((r, u, t) -> foreach(x -> fill!(x, 0), r), PairLinear(zero(T), ω, -ω, zero(T)))
        for (p, u) in ((diagonal, ones(Complex{T}, 2)), (pair, (ones(T, 2), zeros(T, 2))))
            s = TimeStepper(p, u; method)
            @test isconcretetype(fieldtype(typeof(s.kernel), :inverse_miss))
            @test bytes((i, u, s, h) -> adaptive_step!(u, s, isodd(i) ? h : 2h), 6, u, s, h) == 0
        end
    end
end

@testset "the types of the results are known in advance" begin
    problem, u = rotation(Float64), amplitudes(Float64)
    for method in METHODS
        stepper = @inferred TimeStepper(problem, u; method)
        @inferred step!(u, stepper, 0.01)
        WaveTimeSteppers.error_order(stepper.kernel) > 0 && @inferred adaptive_step!(u, stepper, 0.01; atol = 1e-8)
    end
end

end
