# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, Random, Printf
n = 255
k = fftfreq(n, n)
power(a) = [j == 0 ? 0.0 : abs(j)^a for j in k]
ω, w = power(1/2), power(-1/4)

function force!(rate, u, t)
    Ψ = bfft(w .* u)
    rate .= -im .* w .* fft(@. abs2(Ψ) * Ψ) ./ n
end
sea = SemilinearProblem(force!, DiagonalLinear(-im .* ω))
energy(u) = sum(ω .* abs2.(u)) + sum(abs2.(bfft(w .* u)) .^ 2) / 2n

size = 0.35 .* power(-4/5) .* (abs.(k) .< 85)
start = size .* cis.(2π .* rand(Xoshiro(1), n))
for method in (LawsonDP54(), ETDRK43())
    u, drift = copy(start), 0.0
    watch(u, t) = (drift = max(drift, abs(energy(u) / energy(start) - 1)))
    run = evolve!(u, sea, 5.0; method, observe = watch)
    R = phase_ratio(u, sea)
    @printf("%s: R = %.2f, %d calls, energy to %.0e\n",
            method, R, run.evaluations, drift)
end
