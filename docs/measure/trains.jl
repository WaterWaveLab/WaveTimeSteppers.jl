# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Four questions about long runs of the Korteweg–de Vries trains. Which harmonic sets the step? Does the cost depend on
# rounding errors? How does the error of a disturbed train grow? Why does that of a Lawson method rise late?
module Trains
using Random
include("train.jl")
include("shift.jl")
include("pair.jl")
include("threads.jl")
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks

# Follow the exact train and a copy that starts 10⁻¹¹ away from it and takes the same steps. For each time window keep the
# number of steps, their shortest and longest length, the harmonic that sets most of them, that is, whose error is the
# largest relative to its tolerance, and the largest change of the modulus of the harmonics 17 to 32. Then tell the usual
# step, how long it was kept, the mean step after that, and how fast a disturbance grows with equal steps of both lengths.
same_steps(::ETDRK43) = ETDRK4()
same_steps(::Krogstad43) = Krogstad4()
function control(method, rtol; T = 2048.0, windows = 32)
    t = Train(65)
    u, v, s, p = pair(t, method)
    sizes, before, lengths, all_steps, rows = abs.(t.start), copy(u), Dict{Float64,Int}(), Float64[], []
    atol = WaveTimeSteppers.tolerances(nothing, t.problem.linear, u, rtol, T)
    h = WaveTimeSteppers.first_trial(u, s, T, Inf, rtol, atol)
    for i in 1:windows
        stop, who, shortest, longest, upper = i * T / windows, zeros(Int, 33), Inf, 0.0, 0.0
        while current_time(s) < stop
            copyto!(before, u)
            trial = adaptive_step!(u, s, min(h, T - current_time(s)); rtol, atol)
            step!(v, p, trial.taken)
            h = trial.next
            share(j) = abs(s.estimate[j]) / (only(atol) + rtol * max(abs(before[j]), abs(u[j])))
            who[argmax(share.(eachindex(u)))] += 1
            shortest, longest = min(shortest, trial.taken), max(longest, trial.taken)
            upper = max(upper, maximum(j -> abs(abs(u[j]) - sizes[j]), 18:33))
            lengths[trial.taken] = get(lengths, trial.taken, 0) + 1
            push!(all_steps, trial.taken)
        end
        push!(rows, (method, rtol, stop, sum(who), shortest, longest, argmax(who) - 1, maximum(who) / sum(who), upper, distance(u, v)))
    end
    usual = argmax(h -> h * lengths[h], keys(lengths))
    first_usual = findfirst(==(usual), all_steps)
    change = something(findnext(!=(usual), all_steps, first_usual), length(all_steps))       # the last step ends the run
    kept, rest = sum(view(all_steps, 1:change-1)), view(all_steps, change:length(all_steps)-1)
    mean = isempty(rest) ? usual : sum(rest) / length(rest)
    rate(h) = growth(t, same_steps(method), h)
    return rows, (method, rtol, usual, usual * lengths[usual] / T, rate(usual), isempty(rest) ? T : kept, mean, rate(mean))
end

# The calls of a run whose start differs from the exact train by 10⁻¹⁵ in each harmonic. The largest one is about 0.4.
function calls_from(start, method, rtol; T = 2048.0)
    t, rng = Train(65), Xoshiro(start)
    u = [t.start[1]; [t.start[j] + 1e-15cis(2π * rand(rng)) for j in 2:33]]
    calls = Ref(0)
    problem = SemilinearProblem((rate, u, s) -> (calls[] += 1; t.problem.nonlinear!(rate, u, s)), t.problem.linear)
    evolve!(u, problem, T; method, rtol)
    return (method, rtol, start, calls[])
end

# The disturbed train, stopped at the times 1, 2, 4, ... Its harmonics beyond the 32nd are below rounding. The finer grid
# starts from the coefficients of the coarser one, so that one reference serves both.
const stops = 2.0 .^ (0:9)
const late = 128.0:32.0:384.0
widen(u, n) = [u[1:33]; zeros(ComplexF64, n - 65); u[34:65]]
function disturbed(n, method, rtol, times = stops)
    w = wave(:disturbed_train, n)
    u = widen(wave(:disturbed_train, 65).initial, n)
    restart, states, calls, accepted = nothing, Vector{ComplexF64}[], Int[], Int[]
    for t in times
        run = isnothing(restart) ? evolve!(u, w.problem, t; method, rtol) : evolve!(u, w.problem, restart; until = t)
        restart = run.restart
        push!(states, copy(u))
        push!(calls, w.evaluations[])
        push!(accepted, run.accepted)
    end
    return (; n, method, rtol, times, states, calls, accepted)
end

# The growth of the error in each harmonic between the times 128 and 384 with a Lawson method. Beside it the leading term
# of the growth theorem, whose squared couplings are averaged over the train at whole times, for the mean step and half of it.
function rise(run, reference, train)
    e = [log.(abs.(u[17:33] .- reference(t)[17:33])) for (t, u) in zip(run.times, run.states)]
    t = run.times .- sum(run.times) / length(run.times)
    measured = sum(t .* e) ./ sum(abs2, t)
    h = (last(run.times) - first(run.times)) / sum(run.accepted[2:end])
    squares = sum(u -> abs2.(u[1:33]), train) ./ length(train)
    k = κ .* (0:32); Ω = k .^ 3 .+ k
    leading(j, h) = h/2 * sum(36k[j] * k[l] * squares[abs(j-l)+1] * symbol(run.method, h * (Ω[l] - Ω[j])) for l in 2:33 if l != j)
    return [(j - 1, measured[j-16], leading(j, h), leading(j, h/2), h) for j in 17:33]
end
function whole_times()
    w = wave(:disturbed_train, 65)
    return evolve!(copy(w.initial), w.problem, last(late); method = best, rtol = 1e-9, saveat = first(late)+1:last(late)).samples
end

const best = LawsonVerner(6)
pairs = [(m, rtol) for m in (Krogstad43(), ETDRK43()) for rtol in (1e-6, 1e-4, 1e-5)]
sweep = [(n, m, rtol, filter(<=(T), stops)) for (n, T) in ((65, 512), (129, 128))
         for (m, tolerances) in ((LawsonDP54(), (1e-4, 1e-5, 1e-6, 1e-8, 1e-10)), (ETDRK43(), (1e-9, 1e-8, 1e-7, 1e-6, 1e-5))) for rtol in tolerances]
starts = [(i, m, rtol) for rtol in (1e-6, 1e-4) for m in (Krogstad43(), ETDRK43()) for i in 1:7]
parts = ([() -> disturbed(65, best, 1e-12, sort(union(stops, late))), () -> disturbed(65, best, 1e-11),
          () -> disturbed(129, best, 1e-11, filter(<=(32), stops))],
         [() -> calls_from(s...) for s in starts], [() -> control(p...) for p in pairs], [() -> disturbed(s...) for s in sweep],
         [() -> disturbed(65, LawsonDP54(), 1e-8, late), whole_times])
done = in_threads(reduce(vcat, parts))
(reference, second, fine), again, followed, runs, (risen, train) = map(p -> splice!(done, 1:length(p)), parts)
exact(t) = reference.states[findfirst(==(t), reference.times)]
errors(r) = [relative(u, widen(exact(t), r.n)) for (t, u) in zip(r.times, r.states)]
gap = maximum(maximum ∘ errors, (second, fine))
@info "The references agree within $gap"
@assert gap < 1e-9

Main.record("control", "method,rtol,time,steps,shortest,longest,harmonic,share,upper,separation") do row
    foreach(r -> foreach(x -> row(x...), first(r)), followed)
end
Main.record("usual", "method,rtol,step,share,rate,kept,mean,mean_rate") do row
    foreach(r -> row(last(r)...), followed)
end
Main.record("starts", "method,rtol,start,calls") do row
    foreach(r -> row(r...), again)
end
Main.record("disturbed", "points,method,rtol,time,calls,error") do row
    for r in runs, (t, c, e) in zip(r.times, r.calls, errors(r))
        row(r.n, r.method, r.rtol, t, c, e)
    end
end
Main.record("rise", "harmonic,measured,predicted,half,step") do row
    foreach(r -> row(r...), rise(risen, exact, train))
end
end
