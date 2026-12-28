# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Mistakes that a beginner makes. Each must stop the run before it changes anything, with a message that tells the repair.
module MessageTests
using Test, WaveTimeSteppers
using Random: Xoshiro

nothing_else!(rate, u, t) = foreach(x -> fill!(x, 0), components(rate))
const rotation = SemilinearProblem(nothing_else!, PairLinear(0, 1, -1, 0))        # x′ = y, y′ = −x
const still = SemilinearProblem(nothing_else!)

@testset "two fields need two arrays" begin
    x = [1.0]
    @test_throws "the same array" evolve!((x, x), rotation, π / 2; step = π / 2)
    @test x == [1.0]
    u = (x, copy(x))
    s = TimeStepper(rotation, u)
    @test_throws "the same array" step!((x, x), s, π / 2)
    step!(u, s, π / 2)
    @test first(u) ≈ [1.0] && last(u) ≈ [-1.0]
    @test_throws "the same array" interpolate!((x, x), s, π / 4)
    storage = [1.0, 1.0]                                                          # two parts of one array are as good
    evolve!((view(storage, 1:1), view(storage, 2:2)), rotation, π / 2; step = π / 2)
    @test storage ≈ [1.0, -1.0]
    a, b = zeros(3), zeros(2, 2)
    for v in ((view(a, 1:2), view(a, 2:3)), (a, view(a, 1:3)), (view(b, :, 1), view(b, 1, :)))
        @test_throws "overlapping slices" evolve!(v, rotation, π / 2; step = π / 2)
    end
    @test iszero(a)
    step!((view(b, :, 1), view(b, :, 2)), TimeStepper(rotation, (ones(2), ones(2))), 0.1)      # two columns do not overlap
    step!((view(b, 1, :), view(b, 2, :)), TimeStepper(rotation, (ones(2), ones(2))), 0.1)      # nor do two rows
end

@testset "a message names the mistake and its repair" begin
    @test_throws "holds no array" evolve!((), still, 1)
    @test_throws "field 1 holds Int64" evolve!([1], still, 1)
    @test_throws "field 2 holds Int64" evolve!(([1.0], [0]), still, 1)
    @test_throws "for example ([1.0], [0.0])" evolve!((1.0, 0.0), rotation, 1)
    @test_throws "for example (η, zero(η))" evolve!([1.0], rotation, 1)
    @test_throws "with its parentheses" evolve!([1.0], still, 1; method = ETDRK43)
    @test_throws "at t = 2.0" evolve!(([1.0], [NaN]), rotation, (2.0, 3.0))
    noisy = SemilinearProblem(nothing_else!, DiagonalLinear(-1.0); noise = WhiteNoise(0.5))
    @test_throws "instead of the tolerances" evolve!([1.0], noisy, 1; rtol = 1e-5)
    @test_throws "give one number" evolve!([1.0], SemilinearProblem(nothing_else!, DiagonalLinear([-1.0, -2.0])), 1)
    @test_throws "let it write zeros" SemilinearProblem(nothing, DiagonalLinear([-1.0]))
end

@testset "a misprint in a formula of one's own" begin
    heun(; changes...) = LawsonRungeKutta(; nodes = (0, 1), rows = ((1,),), weights = (1//2, 1//2), companion = (1, 0), changes...)
    @test method_order(heun()) == 2
    @test_throws "the first node is 0" heun(nodes = (1//2, 1))
    @test_throws "2 nodes need 1 rows" heun(rows = ((), (1,)))
    @test_throws "add up to 0.5 and its node is 1" heun(rows = ((1//2,),))
    @test_throws "one weight for each of the 2 stages" heun(weights = (1//2, 1//4, 1//4))
    @test_throws "add up to 1" heun(weights = (1//2, 1//3))
    @test_throws "in the companion" heun(companion = (1, 1))
    @test_throws "repeats the weights" heun(companion = (1//2, 1//2))
    @test_throws "finite real numbers" heun(weights = (1//2, NaN))
end

@testset "a field over a rectangle is one array like any other" begin
    κ = [hypot(k, 0.6l) for k in 0:4, l in -3:3]
    linear(κ) = PairLinear(0.0, κ, -9.81, 0.0)
    @test occursin("b = array of 5 × 7,", string(linear(κ)))
    @test startswith(string(DiagonalLinear(-im .* κ)), "DiagonalLinear on 1 field: 5 × 7 rates, real")
    @test string(WhiteNoise(0.0, κ)) == "WhiteNoise with 0.0; 5 × 7 amplitudes from 0.0 to $(maximum(κ))"
    force!(rate, u, t) = (rate[1] .= -0.05 .* u[2] .^ 2; rate[2] .= 0.05 .* u[1] .^ 2)
    start = [complex(0.02k, 0.01l) for k in 1:5, l in 1:7], [complex(0.01k, -0.02l) for k in 1:5, l in 1:7]
    function finish(shape, noisy)
        u, rates = map(copy ∘ shape, start), shape(κ)
        p = SemilinearProblem(force!, linear(rates); noise = noisy ? WhiteNoise(0.0, rates) : nothing)
        noisy ? evolve!(u, p, 0.4; step = 0.1, rng = Xoshiro(9)) : evolve!(u, p, 0.4; rtol = 1e-5)
        return map(vec, u)
    end
    @test all(noisy -> finish(identity, noisy) == finish(vec, noisy), (false, true))
    turned = zeros(7, 5), zeros(7, 5)
    @test_throws DimensionMismatch evolve!(turned, SemilinearProblem(nothing_else!, linear(κ)), 1; step = 1)
end

@testset "a wave that grows is no mistake" begin
    x = [1.0]
    evolve!(x, SemilinearProblem(nothing_else!, DiagonalLinear(0.5)), 1; step = 0.25)
    @test only(x) ≈ exp(0.5)
end
end
