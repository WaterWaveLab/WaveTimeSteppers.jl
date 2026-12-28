# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Arrays that forbid access by single entries, as those of a graphics card do.

module DeviceTests

using Test, JLArrays, WaveTimeSteppers

const METHODS = [LawsonRK4(), LawsonRK43(), LawsonBS32(), LawsonCashKarp54(), LawsonDP54(), LawsonTsit54(), LawsonVerner.(6:9)...,
    LawsonAdamsBashforth(4), ClassicalRK4(), ETDHeun21(), ETDRK4(), ETDRK43(), DingKang43(), Krogstad4(), Krogstad43(), HochbruckOstermann4(), ETDRK54(), ETDRK54FSAL(), ModifiedLawson(LawsonDP54(), 2),
    GeneralizedLawson(LawsonDP54(), 2), OptimizedLawson(LawsonDP54())]

@testset "arrays of a graphics card" begin
    JLArrays.allowscalar(false)
    gradual(rate, u, t) = (rate .= complex(0.0, -1.0) .* abs2.(u) .* u .* t)
    L = DiagonalLinear([0.0im, -0.1 - 1im, -2im])
    water(rate, (η, ψ), t) = (rate[1] .= η .* ψ; rate[2] .= .-ψ .^ 2 ./ 2)
    pair = SemilinearProblem(water, PairLinear(0, [0.0, 1.0, 2.0], -9.81, 0))
    for method in METHODS
        settings = method in (LawsonRK4(), ClassicalRK4(), LawsonAdamsBashforth(4), ETDRK4(), Krogstad4(), HochbruckOstermann4()) ? (; step = 0.05) : (; rtol = 1e-5)
        if !(method in (LawsonCashKarp54(), LawsonVerner.(7:9)...))
            u, v = ComplexF64[1, 0.5, 0.25], JLArray(ComplexF64[1, 0.5, 0.25])
            if method == DingKang43()
                @test_throws ArgumentError evolve!(v, SemilinearProblem(gradual, L), 1.0; method)
            end
            single = method == DingKang43() ? (; step = 0.05) : settings
            evolve!(u, SemilinearProblem(gradual, L), 1.0; method, single...)
            run = evolve!(v, SemilinearProblem(gradual, L), 1.0; method, saveat = 0.525, single...)
            @test Array(v) ≈ u rtol = 1e-13
            @test only(run.samples) isa JLArray
        end
        method isa OptimizedLawson && continue
        u = ([0.0, 0.1, 0.05], [0.0, 0.0, 0.1])
        v = map(JLArray, u)
        evolve!(u, pair, 1.0; method, settings...)
        evolve!(v, pair, 1.0; method, settings...)
        @test all(map((x, y) -> isapprox(Array(x), y; rtol = 1e-12), v, u))
    end
    # The warning about a damping of fast waves written in N, on one field and on a pair.
    damping(rate, u, t) = foreach((r, x) -> (r .= .-x ./ 2), components(rate), components(u))
    for (v, L) in ((JLArray([1.0 + 0.0im]), DiagonalLinear([2e6π * im])), (map(JLArray, ([1.0], [0.0])), PairLinear([0.0], [2e5π], [-2e7π], [0.0])))
        @test_logs (:warn, r"faster than the steps") evolve!(v, SemilinearProblem(damping, L), 0.01)
    end
    noisy = SemilinearProblem(gradual, L; noise = WhiteNoise(0.1))
    v = JLArray(ones(ComplexF64, 3))
    @test evolve!(v, noisy, 1.0; step = 0.1).accepted == 10
    noisy = SemilinearProblem(water, PairLinear(0, [0.0, 1.0, 2.0], -9.81, 0); noise = WhiteNoise(0, 0.1))
    @test evolve!(map(JLArray, (ones(3), ones(3))), noisy, 1.0; step = 0.1).accepted == 10
end

end
