# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, Random, Printf
n, seas = 32, 64
k = abs.(fftfreq(n, n)) .* ones(1, seas)
w = [j == 0 ? 0.0 : j^(-1/4) for j in k]
γ = @. 0.05 + 2 * (k / 16)^6
σ = @. 0.2 * (3 <= k <= 6)

function force!(rate, u, t)
    Ψ = bfft(w .* u, 1)
    rate .= -im .* w .* fft(abs2.(Ψ) .* Ψ, 1) ./ n
end
sea = SemilinearProblem(force!, DiagonalLinear(@. -γ - im * √k);
                        noise = WhiteNoise(σ))

function steady(h)
    u, rng, loss = zeros(ComplexF64, n, seas), Xoshiro(1), zeros(n, seas)
    evolve!(u, sea, 100; step = h, rng)
    watch(u, t) = (loss .+= 2γ .* abs2.(u))
    run = evolve!(u, sea, 1000; step = h, rng, observe = watch)
    loss ./= (run.accepted + 1) * sum(abs2, σ) / seas
    function statistics(modes)
        s = sum(loss .* modes; dims = 1)
        m = sum(s) / seas
        return m, sqrt(sum(abs2, s .- m) / (seas * (seas - 1)))
    end
    return statistics(true)..., statistics(σ .== 0)...
end
for h in (1/4, 1/8, 1/16)
    @printf("h = %.4f: loss %.3f ± %.3f, outside the band %.3f ± %.3f\n",
            h, steady(h)...)
end
