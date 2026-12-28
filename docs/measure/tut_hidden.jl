# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Printf

function rot_ratio(θ, method)
    prob = SemilinearProblem((r, u, t) -> (r[1] = cis(θ * t)),
                             DiagonalLinear([θ * im]))
    u = ComplexF64[0]
    st = TimeStepper(prob, u; method)
    adaptive_step!(u, st, 1.0; rtol = 1e6, atol = 1e6)
    err = abs(u[1] - cis(θ))
    est = abs(st.estimate[1])
    return err, est, err / est
end

function build_theta_grid()
    poles = (8.986818915818127, 15.450503673875414, 21.808243318857798, 8π)
    offsets = (-0.2, -0.08, -0.03, -0.01, -0.003, -0.001, -3e-4, -1e-4,
               -1e-5, -1e-6, 1e-6, 1e-5, 1e-4, 3e-4, 0.001, 0.003,
               0.01, 0.03, 0.08, 0.2)
    pts = collect(range(0.5, 27.0; length = 425))
    for p in poles, d in offsets
        x = p + d
        0.5 <= x <= 27.0 && push!(pts, x)
    end
    # Exclude exact zeros of the FSAL denominator so every stored ratio is finite.
    filtered = filter(x -> all(p -> abs(x - p) >= 9e-7, poles), pts)
    return sort!(unique!(filtered))
end

function run_driven_sweep()
    prob = SemilinearProblem(DiagonalLinear([1.0im, 8.0im])) do r, u, t
        r[1] = 0
        r[2] = -6im * u[1]^2
    end
    exact = [cis(5.0), cis(10.0)]
    rtols = [10.0^(-(3.0 + 0.5 * k)) for k in 0:12]
    rows = NTuple{4,Float64}[]
    for rtol in rtols
        errs = ntuple(3) do j
            m = (DingKang43(), ETDRK43(), ETDRK54())[j]
            u = ComplexF64[1, 1]
            evolve!(u, prob, 5.0; method = m, rtol)
            sqrt(sum(abs2, u .- exact) / sum(abs2, exact))
        end
        push!(rows, (rtol, errs[1], errs[2], errs[3]))
    end
    return rows
end

outpath = joinpath(@__DIR__, "..", "data", "tut_hidden.csv")
mkpath(dirname(outpath))
open(outpath, "w") do io
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, "panel,x,col1,col2,col3")
    for θ in build_theta_grid()
        err, _, r_fsal = rot_ratio(θ, ETDRK54FSAL())
        _, _, r_54 = rot_ratio(θ, ETDRK54())
        @assert isfinite(r_fsal) && isfinite(r_54) && r_54 < 1.0
        @printf(io, "rotating,%.10f,%.10e,%.10e,%.10e\n", θ, r_fsal, r_54, err)
    end
    for (rtol, e_dk, e_43, e_54) in run_driven_sweep()
        @assert e_dk > 0.03 && e_43 < rtol && e_54 < 1e-3 * rtol
        @printf(io, "driven,%.10e,%.10e,%.10e,%.10e\n", rtol, e_dk, e_43, e_54)
    end
end
println("Wrote ", outpath)
