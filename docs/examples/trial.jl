# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, LinearAlgebra, Printf
n, period = 129, 40.0
x = (0:n-1) .* (period / n)
k = (2π / period) .* rfftfreq(n, n)
field(u) = irfft(n .* u, n)
force!(rate, u, t) = (rate .= -3im .* k .* rfft(field(u) .^ 2) ./ n)
wave = SemilinearProblem(force!, DiagonalLinear(im .* k .^ 3))
start = rfft(@. 2sech(x - 10)^2 + sech((x - 20) / 2)^2 / 2) ./ n

function follow(method, rtol)
    u = copy(start)
    run = evolve!(u, wave, 5.0; method, rtol)
    return u, run.evaluations
end
best, _ = follow(LawsonDP54(), 1e-12)
R = phase_ratio(best, wave)
@printf("R = %.1f\n", R)
for method in (ETDRK43(), LawsonDP54()), rtol in (1e-4, 1e-6, 1e-8)
    u, calls = follow(method, rtol)
    @printf("%-12s rtol = %.0e: %5d calls, error %.0e\n",
            method, rtol, calls, norm(u - best) / norm(best))
end
