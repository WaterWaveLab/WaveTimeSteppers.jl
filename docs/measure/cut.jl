# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Cut
using WaveTimeSteppers
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks

# The disturbed train with all its harmonics, with the first `last` ones only, or with the damping γk² in the linear part.
function follow(n, method; last = n ÷ 2, γ = 0.0, rtol = 1e-6)
    w = wave(:disturbed_train, n)
    u = copy(w.initial)
    silent = findall(abs.(w.k) .> (last + 1/2) * w.k[2])
    u[silent] .= 0
    linear = DiagonalLinear(im .* w.k .^ 3 .- γ .* w.k .^ 2)
    problem = SemilinearProblem(linear) do rate, v, t
        w.problem.nonlinear!(rate, v, t)
        rate[silent] .= 0
    end
    evolve!(u, problem, w.duration; method, rtol)
    return u, w.evaluations[]
end

# The last column tells how far the change of the problem moves the final state, found with a much smaller tolerance.
Main.record("cut", "case,points,method,calls,change") do row
    for n in (65, 129)
        exact(; choice...) = first(follow(n, LawsonVerner(6); rtol = 1e-12, choice...))
        full = exact()
        for (name, choice) in (("all", (;)), ("fourteen", (; last = 14)), ("damped", (; γ = 0.001)))
            change = relative_error(exact(; choice...), full)
            for method in (ETDRK43(), LawsonDP54())
                row(name, n, method, last(follow(n, method; choice...)), change)
            end
        end
    end
end
end
