# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Gain
using WaveTimeSteppers
const W = WaveTimeSteppers

# Run the control in a private copy of the same library. All the turns pass
# the first test. Bypass only the forced-state comparison in this copy.
module Control
include(pathof(parentmodule(@__MODULE__).W))
WaveTimeSteppers.answers(kind::Int8, r::ComplexF64, n::ComplexF64) = kind != 0
end

function measure(lib, x, y, steps)
    u = ones(ComplexF64, length(x))
    wave = lib.SemilinearProblem((rate, u, t) -> (@. rate = im * y * u), lib.DiagonalLinear(-im .* x))
    s = lib.TimeStepper(wave, u; method = lib.GeneralizedLawson())
    @assert s.method == lib.GeneralizedLawson(lib.LawsonDP54(), 2)
    for j in 1:steps
        lib.step!(u, s, 1.0)
    end
    @assert all(==(1), only(s.kernel.polynomial.kinds))
    log.(abs.(u)) ./ steps
end

function grid()
    turns = (-100:100) ./ 100
    x = repeat(turns, outer=length(turns))
    y = repeat(turns, inner=length(turns))
    steps = 2000
    control = Control.WaveTimeSteppers
    @assert !W.answers(Int8(1), 2.0+0im, 1.0+0im)
    @assert control.answers(Int8(1), 2.0+0im, 1.0+0im)
    with = measure(W, x, y, steps)
    without = measure(control, x, y, steps)
    @assert all(isfinite, with) && all(isfinite, without)
    @assert with == reverse(with) && without == reverse(without)
    Main.record("gain", "h_omega,h_nu,steps,with_test,without_test") do row
        for i in eachindex(x)
            row(x[i], y[i], steps, with[i], without[i])
        end
    end
end

function examples()
    # Magnitude of the constant-force quadrature defect at ten radians.
    tab = W.table(Float64, LawsonDP54())
    z = 10.0im
    defect = abs(phi(1,z) - sum(b * exp((1-c)*z) for (b,c) in zip(tab.b,tab.c)))
    # On the second step GeneralizedLawson fits a line through the two rates.
    h = 0.1
    u = [0.0]
    wave = SemilinearProblem((rate,u,t) -> (rate[1] = exp(-50t)), DiagonalLinear([-0.1]))
    s = TimeStepper(wave, u; method = GeneralizedLawson())
    step!(u, s, h)
    n = exp(-50h)
    @assert abs(n - 0.1 * only(u)) <= n
    step!(u, s, h)
    p = s.kernel.polynomial
    value, slope = p.coefficients
    @assert p.used == 1 && iszero(only(value)) && iszero(only(slope))
    ratio = abs(n - only(p.older)) / n
    @assert ratio ≈ exp(5)-1
    Main.record("rules", "defect_at_ten,slope_ratio") do row
        row(defect, ratio)
    end
end
grid()
examples()
end
