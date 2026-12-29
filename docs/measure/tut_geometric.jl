# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Run the same assertions and use the same accepted steps as the worked example.
include(joinpath(@__DIR__, "..", "examples", "tut_geometric.jl"))

function gm_generate_csv()
    path = joinpath(@__DIR__, "..", "data", "tut_geometric.csv")
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "panel,method,period_or_time,peak_relative_error_or_energy,modified_energy")
        labels = ("ClassicalRK4", "StormerVerlet", "Yoshida4", "BlanesMoan6", "GaussLegendreRK(2)")
        for (label, run) in zip(labels, (gm_rk, gm_orbits..., gm_g2))
            for (period, peak) in enumerate(run.peaks)
                @printf(io, "kepler,%s,%d,%.16e,\n", label, period, peak)
            end
        end
        for (method, run) in zip(gm_methods, gm_flow)
            for (j, E) in enumerate(run.E)
                @printf(io, "allen_cahn,%s,%.16e,%.16e,",
                        nameof(typeof(method)), (j-1)*gm_h, E)
                isnothing(run.Q) || @printf(io, "%.16e", run.Q[j])
                println(io)
            end
        end
    end
    return path
end

gm_generate_csv()
