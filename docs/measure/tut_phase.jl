# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Printf

function generate_tut_phase_csv()
    data_dir = joinpath(@__DIR__, "..", "data")
    mkpath(data_dir)
    out_path = joinpath(data_dir, "tut_phase.csv")

    λ = -100.0 - 100.0im
    bound = SemilinearProblem(DiagonalLinear([λ])) do rate, u, t
        rate[1] = cis(-t) + 0.1 * abs2(u[1]) * u[1]
    end
    b0 = [inv(-im - λ)]
    ref = copy(b0)
    evolve!(ref, bound, 5.0; method = ETDRK54(), rtol = 1e-14, atol = 1e-17)

    stiff = SemilinearProblem(DiagonalLinear([-1000.0])) do rate, u, t
        rate[1] = 1000.0 * cos(t) - sin(t)
    end

    bound_methods = (
        ("ETDRK54", ETDRK54()),
        ("ETDRK43", ETDRK43()),
        ("GeneralizedLawson1", GeneralizedLawson(LawsonDP54(), 1)),
        ("LawsonDP54", LawsonDP54()),
    )
    stiff_methods = (
        ("ETDRK54", ETDRK54()),
        ("ETDRK4", ETDRK4()),
        ("GeneralizedLawson1", GeneralizedLawson(LawsonDP54(), 1)),
        ("LawsonRK4", LawsonRK4()),
    )

    open(out_path, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "panel,method,param,evals,error")
        for (label, method) in bound_methods
            for p in 3:10
                rtol = 10.0^(-p)
                u = copy(b0)
                run = evolve!(u, bound, 5.0; method, rtol)
                err = abs(u[1] - ref[1]) / abs(ref[1])
                @printf(io, "bound,%s,%.1e,%d,%.16e\n",
                        label, rtol, run.evaluations, err)
            end
        end
        for (label, method) in stiff_methods
            for k in 2:9
                h = 2.0^(-k)
                u = [1.0]
                run = evolve!(u, stiff, 1.0; method, step = h)
                err = abs(u[1] - cos(1.0))
                @printf(io, "stiff,%s,%.16e,%d,%.16e\n",
                        label, h, run.evaluations, err)
            end
        end
    end
    return out_path
end

generate_tut_phase_csv()
