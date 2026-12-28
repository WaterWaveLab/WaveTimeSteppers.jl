# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Frames
using WaveTimeSteppers
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks

# The five phases are those of disturbed_train. Only the amplitude changes.
function train(w, amplitude, V)
    u = copy(w.initial)
    for j in 1:5
        d = amplitude * abs(w.initial[2]) * cis(j^2) / 2^(j-1)
        u[j+1] += d
        u[end+1-j] += conj(d)
    end
    linear = DiagonalLinear(im .* (w.k.^3 .+ V .* w.k))
    p = SemilinearProblem(w.problem.nonlinear!, linear)
    name = iszero(amplitude) ? :cnoidal : :disturbed_train
    return BenchmarkWave(name, w.description, w.equation, w.source, (; amplitude,V),
                         w.x,w.k,p,u,w.duration,nothing,w.conserved,w.evaluations)
end

Main.record("frames","amplitude,speed,method,calls") do row
    w = wave(:cnoidal,65)
    for amplitude in (0.0,1e-3)
        if iszero(amplitude)
            target = exact_solution(w,w.duration)
        else
            ref = reference(train(w,amplitude,0))
            @assert ref.difference < 1e-10
            target = ref.state
        end
        for V in (0,1)
            # The field at x + Vt has the extra phase exp(ikVt).
            goal = target .* cis.(w.k .* (V*w.duration))
            trials = compare(train(w,amplitude,V), ETDRK43(), LawsonDP54();
                             target=goal, errors=(1e-6,), repeats=0)
            for r in cost_at(trials,1e-6)
                row(amplitude,V,r.method,round(Int,r[3]))
            end
        end
    end
end
end
