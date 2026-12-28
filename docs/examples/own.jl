# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers
heun = LawsonRungeKutta(nodes = (0, 1), rows = ((1,),),
                        weights = (1//2, 1//2), companion = (1, 0))
cubic!(rate, u, t) = (rate .= im .* abs2.(u) .* u)
wave = SemilinearProblem(cubic!, DiagonalLinear([-2.0im]))
function gap(h)
    u = [1.0 + 0.0im]
    evolve!(u, wave, 1.0; method = heun, step = h)
    return abs(u[1] - cis(-1))
end
measured = log2(gap(0.02) / gap(0.01))
println("Order ", method_order(heun),
        ", measured ", round(measured; digits = 2))
