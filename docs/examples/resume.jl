# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Serialization
decay = SemilinearProblem((rate, u, t) -> (rate .= .-u.^2))
restart = deserialize("decay.restart")
u = copy(restart.state)
run = evolve!(u, decay, restart)
println("t = ", run.time, ", samples kept = ", length(run.samples),
        ", error = ", round(u[1] - 1/4; sigdigits = 1))
