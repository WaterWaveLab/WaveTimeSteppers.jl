# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, Printf
n, period = 64, √2 * π
x = (0:n-1) .* (period / n)
k = (2π / period) .* fftfreq(n, n)
c = √0.5 .* cos.(√2 .* x)
breather(t) = @. cis(t) * (c + im * sinh(t)) / (c - cosh(t))
field(u) = ifft(n .* u)
cubic!(rate, u, t) = (ψ = field(u); rate .= fft(@. im * abs2(ψ) * ψ) ./ n)
wave = SemilinearProblem(cubic!, DiagonalLinear(-0.5im .* k .^ 2))

function follow(rtol, method)
    u, worst = fft(breather(-5.0)) ./ n, 0.0
    function compare(u, t)
        worst = max(worst, maximum(abs, field(u) - breather(t)))
    end
    run = evolve!(u, wave, (-5, 5); rtol, method, observe = compare)
    return run.evaluations, worst
end

for rtol in (1e-6, 1e-8, 1e-10)
    a = follow(rtol, ETDRK43())
    b = follow(rtol, GeneralizedLawson(LawsonDP54(), 1))
    @printf("rtol = %.0e: %6d calls, error %.1e or %5d calls, error %.1e\n",
            rtol, a..., b...)
end
