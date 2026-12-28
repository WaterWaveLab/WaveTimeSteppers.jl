# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Ensemble
include("../examples/noise.jl")
Main.record("noise", "t,variance,exact,standard_error") do row
    for (t, v) in zip(times, run.samples)
        exact = -expm1(-t)
        row(t, mean_square(v), exact, exact / sqrt(length(v)))
    end
end
end

# The stationary density for du = −(u + u³)dt + dW is proportional to
# exp(−u² − u⁴/2). Propagate probability masses instead of drawing samples.
module Stationary
using WaveTimeSteppers, LinearAlgebra
const law = SemilinearProblem((r,u,t) -> (@. r = -u^3), DiagonalLinear(-1.0))

function moments(h, x)
    dx = step(x)
    kick(from, v) = [exp(-(a-b)^2 / (2v)) * dx / sqrt(2π*v) for a in x, b in from]
    y = collect(x)
    evolve!(y, law, h; method=LawsonRK4(), step=h)
    after = kick(y, -expm1(-2h)/2)
    half = WaveTimeSteppers.half_deviation(h, -1.0)^2
    first, second = kick(x, half), kick(y, half)
    p = @. exp(-x^2 - x^4/2)
    q, r, buffer = copy(p), copy(p), similar(p)
    for _ in 1:ceil(Int, 12/h)
        mul!(buffer, after, q)
        q, buffer = buffer, q
        mul!(buffer, first, r)
        mul!(r, second, buffer)
    end
    square(v) = dot(x.^2, v) / sum(v)
    exact = square(p)
    return exact, square(q)/exact - 1, square(r)/exact - 1
end

Main.record("weak", "step,exact,after,split") do row
    for h in (0.1, 0.05, 0.025, 0.0125)
        row(h, moments(h, -4.0:0.02:4.0)...)
    end
end
end
