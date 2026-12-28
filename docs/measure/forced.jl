# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Which method serves waves under a random force? Two statistics of the steady state at the same number of calls to N. The
# interaction conserves Σ|u_k|², so that the damping removes in the mean what the noise feeds, whatever the interaction does.
# The flux is the part of this loss that falls to the modes without noise.
module Forced
using WaveTimeSteppers, FFTW, Random
include("threads.jl")
FFTW.set_num_threads(1)
const runs = 64

# The sea of docs/examples/forced.jl.
function sea()
    n = 32
    k = abs.(fftfreq(n, n)) .* ones(1, runs)
    w = [j == 0 ? 0.0 : j^(-1/4) for j in k]
    γ = @. 0.05 + 2 * (k / 16)^6
    σ = @. 0.2 * (3 <= k <= 6)
    problem = SemilinearProblem(DiagonalLinear(@. -γ - im * √k); noise = WhiteNoise(σ)) do rate, u, t
        Ψ = bfft(w .* u, 1)
        rate .= -im .* w .* fft(abs2.(Ψ) .* Ψ, 1) ./ n
    end
    return problem, γ, σ, zeros(ComplexF64, n, runs)
end

# The harmonics 1 to 10 of u_t + u u_x + u_xxx = u_xx/5, with noise on the first two and products without aliasing.
function wave()
    n = 32
    k = (0:n÷2) .* ones(1, runs)
    keep = k .<= 10
    γ = k .^ 2 ./ 5
    σ = @. 0.3 * (1 <= k <= 2)
    problem = SemilinearProblem(DiagonalLinear(@. -γ + im * k^3); noise = WhiteNoise(σ)) do rate, u, t
        v = irfft(n .* keep .* u, n, 1)
        rate .= -im .* k ./ 2 .* keep .* rfft(v .^ 2, 1) ./ n
    end
    return problem, γ, σ, zeros(ComplexF64, n ÷ 2 + 1, runs)
end

function steady(make, method, step, T)
    problem, γ, σ, u = make()
    loss, flux, rng, quiet = zeros(1, runs), zeros(1, runs), Xoshiro(1), iszero.(σ)
    function watch(u, t)
        x = 2 .* γ .* abs2.(u)
        loss .+= sum(x; dims = 1)
        flux .+= sum(quiet .* x; dims = 1)
    end
    evolve!(u, problem, 100; step, method, rng)
    run = evolve!(u, problem, T; step, method, rng, observe = watch)
    gain = (run.accepted + 1) * sum(abs2, σ[:, 1])
    ratio = phase_ratio(u, problem)
    return map((loss, flux)) do x
        q = x ./ gain
        mean = sum(q) / runs
        return mean, sqrt(sum(abs2, q .- mean) / (runs * (runs - 1)))
    end..., ratio
end

const methods = ((LawsonRK4(), 4), (ETDRK4(), 4), (Krogstad4(), 4), (HochbruckOstermann4(), 5), (LawsonDP54(), 7))
jobs = [(make, m, c, budget) for (make, budget) in ((sea, 16), (wave, 40)) for (m, c) in methods]
append!(jobs, [(sea, ETDRK4(), 4, 128), (wave, ETDRK4(), 4, 320), (sea, ETDRK4(), 3, 8)])   # shorter steps, and the step 3/8
results = in_threads([() -> try
        steady(make, method, calls / budget, make === sea ? 2000 : 1000)
    catch e
        e isa DomainError || rethrow()                                             # the run broke down
        ((NaN, NaN), (NaN, NaN), NaN)
    end for (make, method, calls, budget) in jobs])
Main.record("forced", "wave,method,budget,step,balance,balance_error,flux,flux_error,ratio") do row
    for ((make, method, calls, budget), (balance, flux, ratio)) in zip(jobs, results)
        row(make, method, budget, calls / budget, balance..., flux..., ratio)
    end
end
end
