# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
record("balance", "h,LawsonRK4,GeneralizedLawson2,ETDRK4") do row
    problem = SemilinearProblem(DiagonalLinear(-1000.0)) do rate, u, t
        rate[1] = 1000cos(t) - sin(t)
    end
    methods = (LawsonRK4(), GeneralizedLawson(LawsonDP54(), 2), ETDRK4())
    for k in 2:13
        h = 2.0^-k
        errors = map(methods) do method
            u = [1.0]
            evolve!(u, problem, 1; method, step = h)
            abs(u[1] - cos(1.0))
        end
        row(h, errors...)
    end
end
