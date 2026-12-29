# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers
mkpath(joinpath(@__DIR__, "data"))
function record(f, key, header)
    open(joinpath(@__DIR__, "data", key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        f((args...) -> println(io, join(args, ',')))
    end
end
cases = ("frames", "cut", "breather", "orders", "tables", "damped", "regions", "laws", "balance", "estimate", "gain", "energy", "noise", "phases", "growth", "memory", "current", "ratio")
tut_cases = ("tut_phase", "tut_hidden", "tut_longrun", "tut_stochastic_precision", "tut_imex_ssp", "tut_geometric", "tut_lie_highorder")
selected = isempty(ARGS) ? cases : ARGS
for key in selected
    key in (cases..., tut_cases..., "others", "trains", "forced", "weeks") || error("Choose a measurement from $cases, $tut_cases, others, trains, forced or weeks.")
    include("measure/$key.jl")
end

# The two make targets can run side by side. Keep their output files separate.
if "growth" in selected || "current" in selected
    include("measure/long.jl")
end
