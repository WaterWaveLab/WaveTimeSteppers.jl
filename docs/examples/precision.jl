# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers
function advance(u)
    decay = SemilinearProblem((rate, u, t) -> (rate .= .-u.^2))
    evolve!(u, decay, one(eltype(u)); step = one(eltype(u))/32)
    return u
end
println(advance(Float32[1]))
println(round(only(advance(BigFloat[1])); digits = 10))
