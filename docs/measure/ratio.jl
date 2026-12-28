# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Ratio
using WaveTimeSteppers
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks

# The phase ratio at ten moments of each run, in the middle of ten equal parts.
Main.record("ratio", "wave,time,ratio") do row
    for name in wave_names()
        w = wave(name)
        times = ((1:10) .- 1/2) .* (w.duration / 10)
        run = evolve!(deepcopy(w.initial), w.problem, w.duration; rtol = 1e-8, saveat = times)
        for (t, u) in zip(run.sample_times, run.samples)
            row(name, t, phase_ratio(u, w.problem, t))
        end
    end
end
end
