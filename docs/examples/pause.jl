# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Serialization
decay = SemilinearProblem((rate, u, t) -> (rate .= .-u.^2))
u = [1.0]
run = evolve!(u, decay, 3.0; saveat = [1.0, 2.0], stop_after = 4)
serialize("decay.restart", run.restart)
println("t = ", round(run.time; digits = 3),
        ", samples kept = ", length(run.samples))
