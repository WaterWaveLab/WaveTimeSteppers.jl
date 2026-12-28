# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
include("../examples/pendulum.jl")
record("energy", "method,t,drift") do row
    for m in (LawsonRK4(), Relaxation(LawsonRK4()))
        v = [0.0, 1.0]
        initial = energy(v)
        drift(u, t) = row(m, t, energy(u) - initial)
        evolve!(v, pendulum, 1000; method = m, step = 0.2, observe = drift)
    end
end
