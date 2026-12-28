# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Random
mode = SemilinearProblem(DiagonalLinear(-0.5 - 2im);
                         noise = WhiteNoise(1.0)) do rate, u, t
    fill!(rate, 0)
end
u = zeros(ComplexF64, 32768)
mean_square(u) = sum(abs2, u) / length(u)
times = 0:0.125:5
run = evolve!(u, mode, 5; step = 0.125, saveat = times,
              rng = Xoshiro(17))
println("Mean square = ", round(mean_square(u); digits = 4))
