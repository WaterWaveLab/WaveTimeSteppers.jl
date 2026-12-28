# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW
n = 65
x, k = (0:n-1) .* (2π / n), rfftfreq(n, n)
G = k                                          # for deep water
modes(v) = rfft(v) ./ n
field(u) = irfft(n .* u, n)

function second_order!(rate, (η, ψ), t)
    E, U, W = field(η), field(im .* k .* ψ), field(G .* ψ)
    rate[1] .= .-im .* k .* modes(E .* U) .- G .* modes(E .* W)
    rate[2] .= modes(@. (W^2 - U^2) / 2)
end
sea = SemilinearProblem(second_order!, PairLinear(0, G, -1, 0))

a = 0.1
η = modes(@. a * cos(x) + a^2 / 2 * cos(2x))
ψ = zero(η)
evolve!((η, ψ), sea, π)
height(x) = real(η[1] + 2sum(η[2:end] .* cis.(k[2:end] .* x)))
println("Crest ", round(height(π); digits = 4),
        ", trough ", round(height(0); digits = 4))
