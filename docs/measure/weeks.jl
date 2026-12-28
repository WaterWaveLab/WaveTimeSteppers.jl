# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Longer runs for the chapter on choosing a method. Keep these out of make measure.
module Weeks
using Random
include("train.jl")
include("shift.jl")
include("pair.jl")
include(joinpath(ENV["BENCHMARKS"], "src", "WaterWaveBenchmarks.jl"))
using .WaterWaveBenchmarks

# End a step at each observation, then resume with the saved controller. The moduli of the
# harmonics of the train are constant, so that a change of the short ones is seen after every step.
function train_slices(row, w, rtol, u, restart, times)
    sizes = abs.(w.initial[7:33])
    upper = Ref(0.0)
    look(u, t) = (upper[] = max(upper[], maximum(j -> abs(abs(u[j+6]) - sizes[j]), eachindex(sizes))))
    for t in times
        run = isnothing(restart) ? evolve!(u, w.problem, t; method=ETDRK43(), rtol, observe=look) :
                                   evolve!(u, w.problem, restart; until=t, observe=look)
        restart = run.restart
        x = exact_solution(w, t)
        d, residual = align_crest(u, x, w.k)
        row(rtol,t,relative(u,x),d,residual,upper[],w.evaluations[])
    end
    return restart
end

function slope(times, gaps, start)
    i = start:length(times)
    return ([ones(length(i)) times[i]] \ log.(gaps[i]))[2]
end

function fixed_pair(row, h)
    t = Train(65)
    method = ETDRK4()
    rate = growth(t, method, h)
    # Resolve each predicted e-fold by about 29 observations.
    stride = max(1,round(Int,0.035/rate/h))
    u, v, s, p = pair(t, method)
    times, gaps = [0.0], [distance(u,v)]
    for _ in 1:1200
        crossing = equal_block!(t,h,u,v,s,p,times,gaps,stride)
        if !isnothing(crossing)
            fixed_result(row,h,rate,times,gaps,crossing)
            return
        end
    end
    error("No one per cent crossing after 42 predicted e-folds at h = $h. Extend the time interval.")
end

function fixed_result(row,h,rate,times,gaps,crossing)
    # Leave out the transient and the first value above the linear window.
    i = findall(<(1e-5),gaps)
    measured = slope(times[i],gaps[i],max(1,length(i) ÷ 3))
    row("ETDRK4",h,rate,measured,times[last(i)],gaps[last(i)],crossing)
end

function adaptive_pair(row, rtol)
    t = Train(65)
    adaptive_pair(row,rtol,t,pair(t, ETDRK43())...)
end

function adaptive_pair(row,rtol,t,u,v,s,p)
    T = 4096.0
    times, gaps = [0.0], [distance(u,v)]
    # Use the accepted length itself. Subtracting two rounded clock
    # readings would give the second run a slightly different rotation.
    atol = WaveTimeSteppers.tolerances(nothing,t.problem.linear,u,rtol,T)
    h = WaveTimeSteppers.first_trial(u,s,T,Inf,rtol,atol)
    while current_time(s) < T
        trial = adaptive_step!(u,s,min(h,T-current_time(s));rtol,atol)
        step!(v,p,trial.taken)
        h = trial.next
        if current_time(s) >= length(times)*T/400
            push!(times,current_time(s))
            push!(gaps,distance(u,v))
        end
    end
    @assert current_time(s) == current_time(p)
    measured = slope(times,gaps,length(times) ÷ 4)
    row("ETDRK43",rtol,"",measured,last(times),last(gaps),"")
end

# The quartic term needs a finer grid for its spatial mean.
function invariants(u,k)
    n = length(u)
    f = zeros(eltype(u),4n)
    for j in eachindex(u)
        if !iszero(k[j])
            f[j <= n÷2+1 ? j : j+3n] = u[j] * abs(k[j])^(-1/4)
        end
    end
    φ = bfft(f)
    return sum(abs2,u), dot(sqrt.(abs.(k)),abs2.(u)) + sum(abs2 ∘ abs2,φ)/(8n)
end

function sea(row, method; settings...)
    w = wave(:turbulence,255)
    u = copy(w.initial)
    a, e = invariants(u,w.k)
    restart = nothing
    for t in 2.0 .^ (0:10)
        run = isnothing(restart) ? evolve!(u,w.problem,t;method,settings...) :
                                   evolve!(u,w.problem,restart;until=t)
        restart = run.restart
        action, energy = invariants(u,w.k)
        row(string(method),t,action/a-1,energy/e-1,w.evaluations[])
    end
end

Main.record("weeks","rtol,t,error,shift,shifted_error,upper,calls") do row
    for rtol in (1e-6,1e-4)
        w = wave(:cnoidal,65)
        train_slices(row,w,rtol,copy(w.initial),nothing,256:256:16384)
    end
end
Main.record("slow","method,setting,matrix,measured,t,separation,one_percent") do row
    for h in (0.002,0.004,0.006)
        fixed_pair(row,h)
    end
    for rtol in (1e-4,1e-5,1e-6)
        adaptive_pair(row,rtol)
    end
end
Main.record("sea","method,t,action,energy,calls") do row
    sea(row,ETDRK43();rtol=1e-6)
    sea(row,LawsonDP54();rtol=1e-6)
    sea(row,LawsonRK4();step=0.05)
end
end
