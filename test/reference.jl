# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Every method against numbers computed independently from the printed formulas, to 30 digits.

module ReferenceTests

using Test, TOML, WaveTimeSteppers, DoubleFloats
using WaveTimeSteppers: phi_pair, phi_values, phi_values5, noise_covariance, pair_block, Exponential

const DATA = TOML.parsefile(joinpath(@__DIR__, "reference.toml"))
number(T, x) = Complex{T}(parse(BigFloat, x[1]), parse(BigFloat, x[2]))
distance(x, y, scale = y) = Float64(maximum(abs, x .- y) / maximum(abs, scale))

# The stored arguments are the full matrices, in row order. Compare each
# entry before it can be hidden by the size of another field.
function check_block(T, r, j, F)
    ref = number.(BigFloat, r["phi$j"])
    for (i, v) in enumerate((F.a, F.b, F.c, F.d))
        if iszero(ref[i])
            @test iszero(v)
            continue
        end
        # Only exp(M)₂₂ vanishes at critical damping in this family.
        # Near that zero the subtraction has an absolute rounding error.
        near = j == 0 && i == 4 && endswith(r["case"], "critical")
        condition = near ? maximum(abs, ref) / abs(ref[i]) : 1
        relative = abs(Complex{BigFloat}(v) - ref[i]) / abs(ref[i])
        # Allow rounding in both roots, the scalar functions and the spectral weights.
        @test relative <= 16eps(T) * condition
    end
end

@testset "entries of a pair, $T" for T in (Float32, Float64, Double64, BigFloat)
    for r in DATA["pair_block"]
        @testset "$(r["case"])" begin
            z = number.(BigFloat, r["matrix"])
            M = all(isreal, z) ? T.(real.(z)) : Complex{T}.(z)
            # The same argument at a fractional stage and with a negative step.
            for (t, h) in ((one(T), one(T)), (-one(T)/2, -T(2)))
                check_block(T, r, 0, pair_block(Exponential(t), h, M...))
                values = pair_block(t, h, M...)
                for j in 0:3
                    check_block(T, r, j, values[j+1])
                end
            end
        end
    end
end

# Three complex numbers, each with its own linear rate.
function scalar_problem(T, damped)
    λ = damped ? Complex{T}[-2im, -T(1)/2-3im, -40+5im] : Complex{T}[-2im, -3im, 5im]
    problem = SemilinearProblem(DiagonalLinear(λ)) do rate, u, t
        rate[1] = -im * abs2(u[1]) * u[1] + u[2] * conj(u[3]) + t / 5
        rate[2] = -im * abs2(u[2]) * u[2] + u[3] * conj(u[1]) / 2 + t^2 / 7
        rate[3] = -im * abs2(u[3]) * u[3] + u[1] * u[2] / 3 - t / 3
    end
    return problem, Complex{T}[4+im, -3+2im, T(5)/2-T(7)/2*im] ./ 10
end

# Four pairs of complex numbers, each pair with its own 2 × 2 matrix.
function pair_matrices(T, damped)
    q(x) = Complex{T}(T(numerator(x)) / denominator(x))
    damped && return map.(q, ([-1//10, -1//5, -3//10, -25//1], [13//10, 7//10, 2//5, 6//1],
                              [-2//1, -981//100, -11//10, -6//1], [-1//10, -1//5, -7//10, -25//1]))
    return (zeros(Complex{T}, 4), Complex{T}[T(13)/10, T(7)/10, 0, -2im], Complex{T}[-2, -T(981)/100, -1, -3im], zeros(Complex{T}, 4))
end
function pair_problem(T, damped)
    next(k) = mod1(k + 1, 4)
    problem = SemilinearProblem(PairLinear(pair_matrices(T, damped)...)) do (p, q), (a, b), t
        for k in 1:4
            p[k] = im * b[k] * conj(a[next(k)]) / 2 + a[k] * b[next(k)] / 3 + t / 10
            q[k] = -abs2(a[k]) * b[k] / 2 + im * a[next(k)]^2 / 4 - t^2 / 6
        end
    end
    return problem, (Complex{T}[30+10im, -20+15im, 10-5im, 5+20im] ./ 100, Complex{T}[20-30im, 10+25im, -15+10im, 30-10im] ./ 100)
end
case(T, name) = (startswith(name, "S") ? scalar_problem : pair_problem)(T, endswith(name, "-damped"))
state(T, name, x) = startswith(name, "S") ? ([number(T, z) for z in x],) : ([number(T, z[1]) for z in x], [number(T, z[2]) for z in x])
fields(u) = components(u)
distances(u, v) = maximum(map(distance, fields(u), v))

const METHODS = Dict("RK4" => LawsonRK4(), "RK43" => LawsonRK43(), "BS32" => LawsonBS32(), "CK54" => LawsonCashKarp54(),
    "DP54" => LawsonDP54(), "TSIT54" => LawsonTsit54(), "V6" => LawsonVerner(6), "V7" => LawsonVerner(7), "V8" => LawsonVerner(8),
    "V9" => LawsonVerner(9), "ETDRK4" => ETDRK4(), "KROG4" => Krogstad4(), "KROG43" => Krogstad43(), "HO4" => HochbruckOstermann4(),
    "ETDRK43" => ETDRK43(), "ETDHEUN21" => ETDHeun21(), "ETDRK54" => ETDRK54(), "ETDRK54FSAL" => ETDRK54FSAL(),
    "AB3" => LawsonAdamsBashforth(3), "AB4" => LawsonAdamsBashforth(4))
const BACKWARD = ("CK54", "V7", "V8", "V9")       # stages that go back in time

tolerance(::Type{Float64}, method) = 2e-14
tolerance(::Type{BigFloat}, method) = method == "TSIT54" ? 2e-15 : 1e-28       # Tsitouras: the printed digits

for T in (Float64, BigFloat)
    accuracy = T === Float64 ? 1e-14 : 1e-28
    @testset "the functions φ of a number, $T" begin
        for r in DATA["phi_scalar"], j in 0:4
            value, exact = phi(j, number(T, r["z"])), number(T, r["phi"][j+1])
            limit = accuracy * max(abs(exact), T(1) / 10^30)
            @test abs(value - exact) <= limit
            j <= 3 && @test abs(phi_values(number(T, r["z"]))[j+1] - exact) <= limit
            @test abs(phi_values5(number(T, r["z"]))[j+1] - exact) <= limit
        end
    end

    @testset "the functions φ of a 2 × 2 matrix, $T" begin
        for r in DATA["phi_pair"], j in 0:4
            k, h = round(Int, parse(Float64, r["mode"])), parse(T, r["h"])
            a, b, c, d = getindex.(pair_matrices(T, r["case"] == "P-damped"), k)
            μ, δ = (a + d) / 2, (a - d) / 2
            args = (h * μ, h^2 * (δ^2 + b * c), h^2 * (a * d - b * c))
            E, O = phi_pair(j, args...)
            exact = [number(T, r["phi"][j+1][m][n]) for m in 1:2, n in 1:2]
            @test distance([E+h*O*δ h*O*b; h*O*c E-h*O*δ], exact) <= 4accuracy
            if j <= 3
                E, O = phi_values(args...)[j+1]
                @test distance([E+h*O*δ h*O*b; h*O*c E-h*O*δ], exact) <= 4accuracy
            end
            E5, O5 = phi_values(args..., Val(5))[j+1]
            @test distance([E5+h*O5*δ h*O5*b; h*O5*c E5-h*O5*δ], exact) <= 4accuracy
        end
    end

    @testset "one step and three steps of each method, $T" begin
        for r in DATA["step"]
            name, method = r["case"], METHODS[r["method"]]
            problem, u = case(T, name)
            stepper, h = TimeStepper(problem, u; method, start_time = T(1) / 5), parse(T, r["h"])
            if r["method"] in BACKWARD && endswith(name, "-damped")
                @test_throws "go back in time" step!(u, stepper, h)
                continue
            end
            # The same four stages serve Ding and Kang in equal steps,
            # even on these problems with explicit time dependence.
            if method == ETDRK4()
                v = deepcopy(u)
                dk = TimeStepper(problem, v; method = DingKang43(), start_time = T(1) / 5)
                step!(v, dk, h)
                @test distances(v, state(T, name, r["u1"])) <= tolerance(T, r["method"])
                step!(step!(v, dk, h), dk, h)
                @test distances(v, state(T, name, r["u3"])) <= tolerance(T, r["method"])
            end
            err, start = get(r, "err_inferred", get(r, "err", nothing)), deepcopy(u)
            step!(u, stepper, h)
            @test distances(u, state(T, name, r["u1"])) <= tolerance(T, r["method"])
            if err !== nothing             # a small difference of large terms, so relative to the state
                other = TimeStepper(problem, start; method, start_time = T(1) / 5)
                adaptive_step!(start, other, h; rtol = 1, atol = 1)
                worst = maximum(map(distance, fields(other.estimate), state(T, name, err), fields(u)))
                @test worst <= tolerance(T, r["method"])
                @test start == u           # with and without the stages that serve the estimate alone
            end
            step!(step!(u, stepper, h), stepper, h)
            @test distances(u, state(T, name, r["u3"])) <= tolerance(T, r["method"])
        end
    end

    @testset "eight steps of Adams and Bashforth, $T" begin
        for r in DATA["adams"]
            problem, u = case(T, r["case"])
            stepper = TimeStepper(problem, u; method = METHODS[r["method"]], start_time = T(1) / 5)
            for _ in 1:8
                step!(u, stepper, parse(T, r["h"]))
            end
            @test distances(u, state(T, r["case"], r["u8"])) <= 2tolerance(T, r["method"])
        end
    end

    @testset "the covariance of the random increment, $T" begin
        for r in DATA["noise"]
            k, h = round(Int, parse(Float64, r["mode"])), parse(T, r["h"])
            if r["case"] == "S-damped"
                λ = scalar_problem(T, true)[1].linear.rates[1][k]
                C, exact = abs2(number(T, r["S"][1])) * h * phi(1, 2h * real(λ)), real(number(T, r["C"]))
                @test abs(C - exact) <= accuracy * exact
            else
                M = getindex.(pair_matrices(T, r["case"] == "P-damped"), k)
                p, q, s = noise_covariance(M..., real(number(T, r["S"][1])), real(number(T, r["S"][2])), h)
                exact = [number(T, r["C"][m][n]) for m in 1:2, n in 1:2]
                @test distance([p conj(q); q s], exact) <= 10accuracy
            end
        end
    end
end

end
