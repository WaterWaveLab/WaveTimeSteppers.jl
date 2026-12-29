# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# All the checks: `julia --project -e 'using Pkg; Pkg.test()'`. Some of them only, by the names of their
# files: `Pkg.test(test_args = ["reference", "orders"])`.

using Test

const GROUPS = [
    "reference", "orders", "linear", "stepping", "restarts", "relaxation",
    "messages", "clock", "noise", "precision", "devices", "ratio", "readers",
    "shared_core", "ssp_imex", "symplectic", "energy_stable", "lie_group", "high_order_pinit",
]
const chosen = isempty(ARGS) ? GROUPS : ARGS
issubset(chosen, GROUPS) || error("the groups of checks are $(join(GROUPS, ", ")) (got $(join(ARGS, ", ")))")

@testset "WaveTimeSteppers" begin
    for group in chosen
        @testset "$group" begin
            include("$group.jl")
        end
    end
end
