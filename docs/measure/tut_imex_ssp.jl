# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Run the five checks and reuse the same forced mode and one-step gain.
include(joinpath(@__DIR__, "..", "examples", "tut_imex_ssp.jl"))

function generate_tut_imex_ssp_csv()
    folder = joinpath(@__DIR__, "..", "data")
    mkpath(folder)
    path = joinpath(folder, "tut_imex_ssp.csv")
    methods = (("ARS222", IMEXARS222()), ("ARS443", IMEXARS443()),
               ("SBDF4", IMEXSBDF(4)), ("Laguerre4", LaguerreStep(4)))
    filters = (("First3", LaguerreStep(3; gamma = inv(im_roots[1]))),
               ("Default3", LaguerreStep(3)), ("Default4", LaguerreStep(4)))

    open(path, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "panel,method,argument,value")
        for (label, m) in methods
            for n in (256, 192, 128, 96, 64, 48, 32, 24, 16, 12, 8, 6, 4)
                err = im_error(im_stiff, m, n)
                @assert isfinite(err) && err > 0
                @printf(io, "error,%s,%.16e,%.16e\n", label, 1/n, err)
            end
        end
        for (label, m) in filters
            for j in 0:260
                y = j / 1000
                gain = im_gain(m, y)
                @assert isfinite(gain) && gain > 0
                if label == "First3"
                    j == 200 && @assert gain == im_bad
                else
                    @assert gain <= 1 + 4eps(Float64)
                end
                @printf(io, "gain,%s,%.3f,%.16e\n", label, y, gain)
            end
        end
    end
    return path
end

generate_tut_imex_ssp_csv()
