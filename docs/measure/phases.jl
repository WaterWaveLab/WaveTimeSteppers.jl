# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Phases
using WaveTimeSteppers

# One unit step in parallel for all pairs (ωh, νh), from zero.
turns = collect(-180:180) ./ 120
x = repeat(turns,outer=length(turns))
y = repeat(turns,inner=length(turns))
problem = SemilinearProblem(DiagonalLinear(-2π*im .* x)) do rate, u, t
    @. rate = cis(-2π * y * t)
end
function solve(method)
    u = zeros(ComplexF64, length(x))
    step!(u, TimeStepper(problem, u; method), 1.0)
    return u
end
lawson, etd = solve(LawsonRK4()), solve(ETDRK4())

# Integrate the Lagrange basis 1−3s+2s², 4s−4s², 2s²−s. Evaluate its
# moments independently in high precision, once per linear frequency.
function weights(x)
    z = -2im * big(π) * x
    if iszero(x)
        return (1/6, 2/3, 1/6)
    end
    a = expm1(z)/z
    b = (a-1)/z
    c = (b-1/2)/z
    ComplexF64.((a-3b+4c, 4b-8c, 4c-b))
end
moments = weights.(turns)
function measure()
    mismatch = zeros(2)
    Main.record("phases","wave,force,lawson,etd") do row
        for j in eachindex(x)
            d = x[j] - y[j]
            exact = cispi(-x[j] - y[j]) * sinc(d)
            err = (abs(lawson[j]-exact), abs(etd[j]-exact))
            a,b,c = moments[mod1(j,length(turns))]
            p = a + b*cispi(-y[j]) + c*cispi(-2y[j])
            theory = (abs((2+cospi(d))/3 - sinc(d)), abs(p-exact))
            mismatch .= max.(mismatch, abs.(err .- theory))
            row(x[j],y[j],err...)
        end
    end
    println("Maximum absolute discrepancies, LawsonRK4 and ETDRK4: ", mismatch)
    @assert maximum(mismatch) < 1e-13
end
measure()
Main.record("harmonics","j,wave,force") do row
    h = 0.0057
    for j in 1:6
        k = 1.6944262j
        row(j, -k^3*h/(2π), k*h/(2π))
    end
end
end
