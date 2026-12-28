# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The reciprocal of the first wave satisfies a linear equation with forcing −cos(t). The force on this wave turns too fast
# for the polynomial of the generalised method, which is tested on a mode under a slow force.
record("orders", "method,order,h,error") do row
    setprecision(256) do
        λ = Complex{BigFloat}(0, 3)
        a, b = -λ / (1 + λ^2), -1 / (1 + λ^2)
        exact(t) = inv((1 - a) * exp(-λ*t) + a*cos(t) + b*sin(t))
        problem = SemilinearProblem(DiagonalLinear(λ)) do rate, u, t
            rate[1] = u[1]^2 * cos(t)
        end
        slow = SemilinearProblem((rate, u, t) -> (rate[1] = exp(t/3)), DiagonalLinear([-one(BigFloat)]))
        slow_exact(t) = (3exp(t/3) + exp(-t)) / 4
        for m in (ETDHeun21(), LawsonBS32(), LawsonRK4(), ETDRK43(), ETDRK54(), LawsonDP54(),
                  GeneralizedLawson(LawsonDP54(), 1), LawsonVerner.(6:9)...)
            wave, solution = m isa GeneralizedLawson ? (slow, slow_exact) : (problem, exact)
            for n in (32, 64, 128, 256, 512)
                u = [one(λ)]
                h = BigFloat(2) / n
                evolve!(u, wave, BigFloat(2); method = m, step = h)
                row(repr(string(m)), method_order(m), Float64(h), Float64(abs(u[1] - solution(BigFloat(2)))))
            end
        end
    end
end
