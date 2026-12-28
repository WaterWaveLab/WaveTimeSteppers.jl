# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW
n, period = 64, √2 * π
x = (0:n-1) .* (period / n)
k = (2π / period) .* fftfreq(n, n)
c = √0.5 .* cos.(√2 .* x)
breather(t) = @. cis(t) * (c + im * sinh(t)) / (c - cosh(t))
field(u) = ifft(n .* u)
cubic!(rate, u, t) = (ψ = field(u); rate .= fft(@. im * abs2(ψ) * ψ) ./ n)
wave = SemilinearProblem(cubic!, DiagonalLinear(-0.5im .* k .^ 2))
u = fft(breather(-8.0)) ./ n
run = evolve!(u, wave, (-8.0, 0.0); rtol = 1e-10)
println((computed = maximum(abs, field(u)), exact = 1 + √2))
