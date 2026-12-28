# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Growth
include("train.jl")

step_for(wave, θ) = θ / (3κ * last(wave.k)^2)
methods = (LawsonRK4(), LawsonDP54(), ETDRK4())
train = Train(65)
Main.record("growth_formula", "angle,rk4,dp54") do row
    for θ in 0:0.025:20
        h = step_for(train, θ)
        row(θ, formula_rate(train, methods[1], h), formula_rate(train, methods[2], h))
    end
end

# Stagger the symbols along the curves to distinguish all three resolutions.
Main.record("growth", "points,angle,h,rk4,dp54,etdrk4") do row
    for (n,shift) in zip((33,65,97),(-1/3,0.0,1/3))
        wave = Train(n)
        for θ in (1:20) .- 1/3 .+ shift
            h = step_for(wave, θ)
            row(n, θ, h, (growth(wave, method, h) for method in methods)...)
        end
    end
end

# Six nonlinear evaluations per step for the fifth-order Lawson pair.
Main.record("growth_cost", "points,prediction") do row
    for n in (65,129,257)
        row(n, predicted_cost(LawsonDP54(), n, 6))
    end
end

# Sample the wider range in the chapter on the two smaller grids.
Main.record("etd_growth", "points,angle,etdrk4,etdrk43,krogstad43,dp54") do row
    for n in (33,65)
        wave = Train(n)
        for θ in 0.05:0.05:100
            h = step_for(wave, θ)
            row(n, θ, (growth(wave,m,h) for m in (ETDRK4(),ETDRK43(),Krogstad43(),LawsonDP54()))...)
        end
    end
end
end
