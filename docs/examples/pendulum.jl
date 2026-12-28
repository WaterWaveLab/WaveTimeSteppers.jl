# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers
energy(u) = u[2]^2 / 2 - cos(u[1])
pendulum = SemilinearProblem(energy = energy) do rate, u, t
    rate[1] = u[2]
    rate[2] = -sin(u[1])
end
u = [0.0, 1.0]
evolve!(u, pendulum, 1000; method = Relaxation(LawsonRK4()), step = 0.2)
println("Energy = ", round(energy(u); digits = 12))
