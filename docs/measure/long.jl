# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module LongTrain
using WaveTimeSteppers, LinearAlgebra, FFTW
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks
if "growth" in Main.selected
    using ..Growth: formula_rate
end

const train = wave(:cnoidal, 65)
const period = 2π / train.k[2]
const K = length(train.initial) ÷ 2
include("shift.jl")

function follow(row, name, method, laps)
    times = period .* [2.0^j for j in 0:0.5:log2(laps)]
    push!(times, laps * period)
    run = evolve!(copy(train.initial), train.problem, last(times); method, rtol=1e-6, saveat=times)
    for (t, u) in zip(times, run.samples)
        x = exact_solution(train, t)
        shift, residual = align_crest(u, x, train.k)
        row(name, t, t / period, relative(u, x), shift, residual)
    end
end

# Record the last completed step, even if the following trial overflows.
function fixed(row, summary, h)
    times, peaks = Float64[], Float64[]
    last_time, failure = Ref(0.0), ""
    function inspect(u, t)
        last_time[] = t
        if isempty(times) || t >= times[end] + 1
            push!(times, t)
            push!(peaks, maximum(abs, view(u, K÷2+1:K+1)))
            row(h, t, t / period, peaks[end], relative(u, exact_solution(train,t)))
        end
    end
    early = copy(train.initial)
    evolve!(early, train.problem, 5.0; method=LawsonRK4(), step=h)
    try
        evolve!(copy(train.initial), train.problem, 180.0; method=LawsonRK4(), step=h, observe=inspect)
    catch err
        err isa DomainError && occursin("infinite or undefined", err.msg) || rethrow()
        failure = last_time[] + h
    end
    use = findall(p -> 1e-14 < p < 1e-9, peaks)
    @assert length(use) > 2
    slope = ([ones(length(use)) times[use]] \ log.(peaks[use]))[2]
    positive = (; k=train.k[1:K+1], start=train.initial)
    summary(h, formula_rate(positive, LawsonRK4(), h), slope, relative(early, exact_solution(train, 5.0)), failure)
end

const header = "method,t,periods,error,shift,shifted_error"
if "growth" in Main.selected
    Main.record("upper", "step,t,periods,peak,error") do row
        Main.record("doomed", "step,predicted,measured,error5,breakdown") do summary
            for h in (0.0005, 0.0004, 0.0003, 0.00025)
                fixed(row, summary, h)
            end
        end
    end

    Main.record("long", header) do row
        follow(row, "ETDRK43", ETDRK43(), 1100)
        follow(row, "Relaxation(ETDRK43)", Relaxation(ETDRK43()), 1100)
    end
end

if "current" in Main.selected
    Main.record("long_dp", header) do row
        follow(row, "LawsonDP54", LawsonDP54(), 280)
    end
    Main.record("durations", "wave,points,time") do row
        for name in filter(!in((:linear, :plane_wave)), keys(WaterWaveBenchmarks.WAVES))
            w = wave(name)
            row(name, length(w.x), w.duration)
        end
    end
end
end
