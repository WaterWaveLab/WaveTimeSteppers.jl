# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Twelve waves that are not among the sixteen of WaterWaveBenchmarks, and the travelling trains of the Korteweg–de Vries
# equation. Do the phase ratio and the grid tell which family of methods costs less?
module Others
using WaveTimeSteppers, FFTW, LinearAlgebra
include("threads.jl")
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks
using .WaterWaveBenchmarks: Evaluations, FineGrid, to_grid!, from_grid!, korteweg_de_vries

const solvers = (LawsonDP54(), GeneralizedLawson(LawsonDP54(), 1), ETDRK43())

# On a period of 2π a wave is given by its last index, its duration, the symbol of L, the factor and the power of the
# product, a linear reaction left in N, and its start. Powers 3 and 5 of a complex envelope mean |ψ|²ψ and |ψ|⁴ψ.
packet(x) = (0.46 + 0.11cos(x)) * cis(4x)
const waves = (
    mkdv      = (16, 5, k -> im*k^3,              k -> -2im*k, 3, 0, x -> 0.41 + 0.01cos(x)),
    bo        = (16, 5, k -> im*k*abs(k),         k -> -im*k,  2, 0, x -> 0.51 + 0.04cos(x)),
    kawahara  = (10, 3, k -> im*(k^3 + k^5/10),   k -> -3im*k, 2, 0, x -> 0.17 + 0.01cos(x)),
    rlw       = (32, 6, k -> -im*k/(1 + k^2),     k -> -im*k/(2 + 2k^2), 2, 0, x -> 0.33cos(x) + 0.15sin(2x)),
    derivative = (24, 3, k -> -im*k^2,            k -> -im*k,  3, 0, x -> (0.26 + 0.07cos(x)) * cis(4x)),
    quintic   = (24, 5, k -> -im*k^2/2,           k -> im,     5, 0, packet),
    tail      = (32, 5, k -> -im*k^2/2,           k -> im,     5, 0, x -> packet(x) + 1e-5cis(29x)),
    cgl       = (24, 6, k -> -(0.01 + 0.015im)*k^2 - 2im*k, k -> -0.4 - 0.7im, 3, 0.2, x -> (0.35 + 0.1cos(x)) * cis(3x)),
    allen     = (48, 8, k -> -0.15k^2,            k -> -1.0,   3, 1, x -> 0.18sin(x)),
    allen12   = (48, 12, k -> -0.15k^2,           k -> -1.0,   3, 1, x -> 0.18sin(x)))
const damped = (:cgl, :allen, :allen12)

product(v::Real, power) = v^power
product(v::Complex, power) = abs2(v)^(power ÷ 2) * v

function other_wave(name, scale)
    K, T, symbol, factor, power, reaction, start = waves[name]
    K *= scale; n = 2K + 1
    k, x = Float64[0:K; -K:-1], (2π/n) .* (0:n-1)
    grid, count, c = FineGrid(Float64, n, power), Evaluations(), ComplexF64.(factor.(k))
    envelope = eltype(start.(x)) <: Complex
    problem = SemilinearProblem(DiagonalLinear(ComplexF64.(symbol.(k)))) do rate, u, t
        count[] += 1
        v = to_grid!(j -> u[j], grid)
        v .= envelope ? product.(v, power) : product.(real.(v), power)
        from_grid!((j, z) -> (rate[j] = c[j] * z + reaction * u[j]), grid)
    end
    return finish(name, k, x, problem, fft(ComplexF64.(start.(x))) ./ n, T, count)
end

# The Klein–Gordon equation φ_tt = φ_xx − φ − φ³ for the pair (φ_t, φ).
function klein_gordon(name, scale)
    K = 24scale; n = 2K + 1
    k, x = Float64[0:K; -K:-1], (2π/n) .* (0:n-1)
    grid, count = FineGrid(Float64, n, 3), Evaluations()
    problem = SemilinearProblem(PairLinear(0, -(1 .+ k .^ 2), 1, 0)) do rate, u, t
        count[] += 1
        v = to_grid!(j -> u[2][j], grid)
        v .= real.(v) .^ 3
        from_grid!((j, z) -> (rate[1][j] = -z), grid)
        fill!(rate[2], 0)
    end
    modes(f) = fft(ComplexF64.(f.(x))) ./ n
    speed = name === :kg_rest ? zero : (x -> 0.17sin(x))
    return finish(name, k, x, problem, (modes(speed), modes(x -> 0.45cos(x) + 0.15sin(2x))), 5, count)
end
finish(name, k, x, problem, u, T, count) =
    BenchmarkWave(name, "", "", "", (; damped = name in damped), collect(x), k, problem, u, Float64(T), nothing, u -> (;), count)

# A train of height one and speed c. Its harmonics are 2κ²jqʲ/(1 − q²ʲ), and the first of them fixes the mean. The coarse
# grid keeps the harmonics whose sum beyond the last one exceeds 10⁻¹².
function kdv_train(q, c, scale)
    f = [j * q^j / (1 - q^2j) for j in 1:200]
    κ = 1 / sqrt(8sum(f[1:2:end]))
    a = 2κ^2 .* f
    mean = ((κ^2 + c) * a[1] - 6dot(a[1:end-1], a[2:end])) / 6a[1]
    K = scale * findfirst(K -> 2sum(a[K+1:end]) < 1e-12, 1:200)
    n = 2K + 1
    k, x = κ .* Float64[0:K; -K:-1], (2π/κ/n) .* (0:n-1)
    count = Evaluations()
    u = ComplexF64[mean; a[1:K]; a[K:-1:1]]
    residual = similar(u)
    problem = korteweg_de_vries(k, count)
    problem.nonlinear!(residual, u, 0.0)
    residual .+= im .* (k .^ 3 .+ c .* k) .* u
    @assert norm(residual) < 1e-10 * norm(k .^ 3 .* u)
    w = finish(:train, k, x, problem, u, 5, count)
    return w, u .* cis.(-5c .* k)
end

run(w, method, ε; keywords...) = (u = deepcopy(w.initial); r = evolve!(u, w.problem, w.duration; method, rtol = ε,
    atol = map(a -> ε * (iszero(a) ? 1.0 : maximum(abs, a)), components(u)), keywords...); (u, r))

function price(name, scale, w, target)
    times = ((1:10) .- 1/2) .* (w.duration / 10)
    best, second = w.parameters.damped ? (LawsonVerner(6), LawsonTsit54()) : (LawsonVerner(9), LawsonVerner(7))
    state, r = run(w, best, 30eps(); saveat = times)
    difference = relative_error(state, something(target, first(run(w, second, 50eps()))))
    @assert difference < 5e-11
    ratios = sort([phase_ratio(u, w.problem, t) for (u, t) in zip(r.samples, r.sample_times)])
    trials = compare(w, solvers...; settings = 10.0 .^ (-2:-1/4:-12), target = something(target, state), repeats = 0,
                     max_evaluations = 6_000_000)
    costs = cost_at(trials, 1e-3, 1e-6, 1e-9)
    return map(solvers) do m
        c = only(filter(r -> r.method == string(m), costs))
        (name, length(w.x), scale, (ratios[5] + ratios[6]) / 2, difference, repr(string(m)), c[3], c[4], c[5])
    end
end

jobs = Any[]
for scale in 1:2
    for name in keys(waves); push!(jobs, () -> price(name, scale, other_wave(name, scale), nothing)); end
    for name in (:kg, :kg_rest); push!(jobs, () -> price(name, scale, klein_gordon(name, scale), nothing)); end
    for c in (16, 4, 1, 0.25), q in (0.5, 0.15, 0.04)
        push!(jobs, () -> price("train_$(c)_$q", scale, kdv_train(q, c, scale)...))
    end
end
results = in_threads(jobs)
Main.record("others", "wave,points,scale,ratio,difference,method,three,six,nine") do row
    foreach(rows -> foreach(r -> row(r...), rows), results)
end
end
