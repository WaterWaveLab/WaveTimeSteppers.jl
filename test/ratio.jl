# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module RatioTests

using Test, DoubleFloats, JLArrays, WaveTimeSteppers

# The difference along the motion loses about half the digits to rounding.
const tol = 8sqrt(eps(Float64))

@testset "a force turning at the rate t" begin
    for T in (Float32, Float64, Double64, BigFloat)
        u = Complex{T}[1]
        calls = Ref(0)
        p = SemilinearProblem(DiagonalLinear(-5im)) do r, u, t
            calls[] += 1
            r .= cis(-t^2 / 2)
        end
        R = phase_ratio(u, p, 2)
        @test R isa T
        @test R ≈ T(3)/2 rtol = 8sqrt(eps(T))       # |5 − 2| / 2
        @test calls[] == 2 && u == Complex{T}[1]
    end
end

@testset "waves in one field and in separate fields" begin
    p = SemilinearProblem(DiagonalLinear([-3im, -7im])) do r, u, t
        r .= cis.(-t .* [1, 3]) .* [1, 2]
    end
    # The two differences have amplitudes 2 and 8, the derivatives 1 and 6.
    @test phase_ratio(ComplexF64[1, 1], p) ≈ sqrt(68/37) rtol = tol
    q = SemilinearProblem(DiagonalLinear(-1, -4)) do (x, y), u, t
        x .= 1 + t
        y .= 1000(1 + 2t)
    end
    # In units of each force the differences are 2 and 6, the derivatives 1 and 2.
    @test phase_ratio(([2.0], [1000.0]), q) ≈ sqrt(40/5) rtol = tol
end

@testset "the cubic changes the frequency or stops the wave" begin
    wave(a) = SemilinearProblem((r, u, t) -> (r .= im .* a .* abs2.(u) .* u), DiagonalLinear(-3im))
    u = ComplexF64[1]
    @test phase_ratio(u, wave(-1)) ≈ 1/4 rtol = tol  # frequency 3 + 1
    @test phase_ratio(u, wave(3)) == Inf
    JLArrays.allowscalar(false)
    @test phase_ratio(JLArray(u), wave(-1)) ≈ 1/4 rtol = tol
end

@testset "one complex wave written in two real fields" begin
    # For z = x + i y/s and N = 1 + t + i, N′ + 3iN = −2 + 3i at time zero.
    p = SemilinearProblem((r, u, t) -> (r .= 1 + t + im), DiagonalLinear(-3im))
    @test phase_ratio(ComplexF64[1], p) ≈ sqrt(13) rtol = tol
    for (s, a) in ((1., 1.), (1000., 1.), (1., 1e100), (1., 1e-100))
        q = SemilinearProblem(PairLinear(0, 3a/s, -3a*s, 0)) do (x, y), u, t
            x .= a*(1 + a*t)
            y .= a*s
        end
        @test phase_ratio((JLArray([1.0]), JLArray([0.0])), q) ≈ sqrt(13) rtol = tol
    end
end

@testset "a mode without coupling and a field outside the pair" begin
    # The second mode of the pair does not oscillate, so its force does not count.
    L = PairLinear(0, [3, 0], [-3, 0], 0)
    p = SemilinearProblem((r, u, t) -> (r[1] .= [1+t, cis(9t)]; r[2] .= 0), L)
    alone = SemilinearProblem((r, u, t) -> (r[1] .= 1+t; r[2] .= 0), PairLinear(0, 3, -3, 0))
    @test phase_ratio((ones(ComplexF64, 2), zeros(ComplexF64, 2)), p) ≈ sqrt(10) rtol = tol
    @test phase_ratio(([1.0], [0.0]), alone) ≈ sqrt(10) rtol = tol
    # Deep water with the mean and one wave of frequency √g, under a force of frequency two.
    g = 9.81
    deep = SemilinearProblem(PairLinear(0, [0.0, 1.0], -g, 0)) do (x, y), u, t
        x .= (0, cos(2t))
        y .= (0, -sqrt(g) * sin(2t))
    end
    @test phase_ratio(([0.0, 1.0], [0.0, 0.0]), deep) ≈ (sqrt(g) - 2) / 2 rtol = tol
    # A third field has no linear part, and here the only force.
    q = SemilinearProblem((r, u, t) -> (r[1] .= 0; r[2] .= 0; r[3] .= t), L)
    @test phase_ratio((ones(2), zeros(2), ones(1)), q) == 1
end

@testset "changing the units of time and amplitude" begin
    # The force decays at 3a, the free wave at 2a.
    for (a, x) in ((1., 1.), (1e200, 1.), (1e-200, 1.), (1., 1e200), (1., 1e-200))
        p = SemilinearProblem((r, u, t) -> (r .= -a .* u), DiagonalLinear(-2a))
        @test phase_ratio([x], p) ≈ 1/3 rtol = tol
    end
    # The two fields of a pair have units of their own.
    for b in (1., 1e160, 1e180, 1e-180)
        s = sqrt(b)
        p = SemilinearProblem((r, u, t) -> (r[1] .= (2 + 3t) * s; r[2] .= 1 / s), PairLinear(0., b, -1/b, 0.))
        @test phase_ratio(([s], [1/s]), p) ≈ sqrt(8)/3 rtol = tol
    end
end

@testset "rest, a vanishing force and a missing linear part" begin
    force(f, L = NoLinear()) = SemilinearProblem((r, u, t) -> (r .= f(t)), L)
    u = [1.0]
    @test phase_ratio(u, force(t -> 1+t)) == 1
    @test phase_ratio(u, force(t -> t)) == 1
    @test phase_ratio(u, force(t -> 1)) == 0
    @test phase_ratio(u, force(t -> 0)) == 0
    @test phase_ratio(u, force(t -> t, DiagonalLinear(-2))) == 1
    @test phase_ratio(u, force(t -> 1-t+2t^2, DiagonalLinear(-1))) ≈ 0 atol = tol
    @test phase_ratio(u, force(t -> 1+(t-1e12), DiagonalLinear(-2)), 1e12) ≈ 3 rtol = tol
    @test_throws "state" phase_ratio([0.0], force(t -> 1))
    @test_throws "finite" phase_ratio(u, force(t -> Inf))
    @test_throws "finite" phase_ratio(u, force(t -> iszero(t) ? 1 : NaN))
    @test_throws "finite" phase_ratio(Float32[1], force(t -> iszero(t) ? Inf : 1))
end

end
