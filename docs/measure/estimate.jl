# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Estimate
using WaveTimeSteppers

# The term linear in hμ for one step from u = 1. Integer and half-integer
# arguments of cispi preserve exact coincidences of the stage phases.
function signal(turns, c)
    z = 2im * big(π) * turns
    g = (one(c), cispi(turns), cispi(2c * turns), cispi(2turns))
    points = (zero(c), one(c)/2, c, one(c))
    for k in 1:3
        g = ntuple(i -> (g[i+1] - g[i]) / (points[i+k] - points[i]), 4-k)
    end
    (1-c) * only(g) * (2phi(3,z) - phi(2,z)/2)
end

# P integrates the quadratic interpolant through the free phases at 0, 1/2, 1.
# At zero frequency both errors vanish and the ratio is undefined.
function main_error(r)
    z = 2im * big(π) * r
    a, b, d = (phi(j, z) for j in 1:3)
    p = (a - 3b + 4d) + (4b - 8d)*cispi(r) + (4d - b)*cispi(2r)
    abs(cispi(2r)-p)
end

setprecision(256) do
    golden = (1 + sqrt(big"5.0"))/4
    old = big"0.75"
    Main.record("estimate","turns,three_quarters,half_golden") do row
        for j in 1:4800
            r = BigFloat(j)/400
            error = main_error(r)
            a, b = abs(signal(r,old))/error, abs(signal(r,golden))/error
            @assert iszero(a) == iszero(j % 1600)
            @assert !iszero(b)
            row(Float64(r), Float64(a), Float64(b))
        end
    end
    # Verify the complex coefficient using the actual estimate for both pairs.
    for method in (ETDRK43(), Krogstad43()), j in 1:48
        r = BigFloat(j)/4
        μ = -big"1e-25"
        problem = SemilinearProblem((v,u,t) -> (v[1] = μ*u[1]), DiagonalLinear([2im*big(π)*r]))
        u = [complex(one(r))]
        s = TimeStepper(problem, u; method)
        adaptive_step!(u, s, one(r); rtol=1, atol=1)
        @assert isapprox(only(s.estimate)/μ, signal(r,golden); rtol=big"1e-19")
    end
end

# A fast wave whose weak damping stands in N, to the time twenty. The exact solution is e^((iω + μ)t).
Main.record("blind","method,error,steps") do row
    ω, μ, T = 200.0, -0.01, 20.0
    for method in (ETDRK43(), DingKang43())
        u = [1.0 + 0.0im]
        damped = SemilinearProblem((r,u,t) -> (r[1] = μ*u[1]), DiagonalLinear([ω*im]))
        run = evolve!(u, damped, T; method, rtol=1e-6)
        exact = cis(ω*T) * exp(μ*T)
        row(method, abs(only(u) - exact)/abs(exact), run.accepted)
    end
end

# The first two modes of a Korteweg–de Vries wave, the free first one driving the second. The exact solution is (eⁱᵗ, e²ⁱᵗ).
Main.record("driven","method,rtol,error,steps,rejected") do row
    modes = SemilinearProblem((r,u,t) -> (r[1] = 0; r[2] = -6im*u[1]^2), DiagonalLinear([1.0im, 8.0im]))
    for method in (ETDRK43(), DingKang43()), rtol in (1e-6, 1e-9)
        u = [1.0 + 0.0im, 1.0 + 0.0im]
        run = evolve!(u, modes, 5.0; method, rtol)
        exact = [cis(5.0), cis(10.0)]
        row(method, rtol, sqrt(sum(abs2, u .- exact)/sum(abs2, exact)), run.accepted, run.rejected)
    end
end
end
