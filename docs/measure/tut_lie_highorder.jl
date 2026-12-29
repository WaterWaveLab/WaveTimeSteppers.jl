# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module LieHighOrderMeasurements

# Keep the data and the printed checks on exactly the same trajectories.
include(joinpath(@__DIR__, "..", "examples", "tut_lie_highorder.jl"))

function lh_record()
    folder = joinpath(@__DIR__, "..", "data")
    mkpath(folder)
    open(joinpath(folder, "tut_lie_highorder.csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "panel,series,time_or_iteration,defect_or_change")
        for (key, history) in (("ClassicalRK4", lh_rk), ("RKMK4_exp", lh_exp),
                               ("RKMK4_cayley", lh_cay), ("StiefelRKMK4", lh_st),
                               ("StiefelCayley", lh_sc))
            for (j, value) in enumerate(history)
                @printf(io, "geometry,%s,%.17g,%.17g\n", key, j/16, value)
            end
        end
        for (ω, run) in ((1, lh_slow), (3, lh_fast))
            for (k, change) in enumerate(run.residuals)
                @printf(io, "parareal,%d,%d,%.17g\n", ω, k, change)
            end
        end
    end
end

lh_record()
end
