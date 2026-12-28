# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers
drive = SemilinearProblem(DiagonalLinear(-1.0)) do rate, u, t
    rate .= cos(t) .- sin(t)
end
u = [1.0]
s = TimeStepper(drive, u; method = ETDRK4())
for j in 1:64
    step!(u, s, 1/64)
end
println(current_time(s), "  ", round(u[1]; digits = 8))
