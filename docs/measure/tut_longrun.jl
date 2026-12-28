# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, Printf

function kdv_problem(n, period)
    x = (0:n-1) .* (period / n)
    k = (2π / period) .* (0:(n ÷ 2))
    m = 2 * ((3 * n) ÷ 4) + 1
    up = zeros(ComplexF64, m ÷ 2 + 1)
    pf = plan_rfft(zeros(Float64, m))
    pi = plan_irfft(up, m)
    modes(v) = rfft(v) ./ n
    field(u) = irfft(n .* u, n)
    en(u) = abs2(u[1]) + 2 * sum(abs2, @view u[2:end])
    function force!(rate, u, t)
        fill!(up, 0)
        @views up[1:length(u)] .= m .* u
        w = pf * ((pi * up) .^ 2)
        @views rate .= (-3im / m) .* k .* w[1:length(u)]
    end
    prob = SemilinearProblem(force!, DiagonalLinear(im .* k .^ 3); energy = en)
    return (; x, k, modes, field, energy = en, prob)
end

soliton(x, t, a, P) =
    [a * sech(sqrt(a / 2) * (mod(xi - 2a * t, P) - P / 2))^2 for xi in x]

function generate()
    out = joinpath(@__DIR__, "..", "data", "tut_longrun.csv")
    open(out, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "section,x,val1,val2,val3")

        # Left panel: evaluations vs odd grid size n on periodic KdV wave (rtol = 1e-7).
        for n in (65, 129, 257)
            s = kdv_problem(n, 2π)
            u0 = s.modes(0.5 .+ 0.5 .* cos.(s.x))
            c_e4 = evolve!(copy(u0), s.prob, 1.0; method = ETDRK43(), rtol = 1e-7).evaluations
            c_e5 = evolve!(copy(u0), s.prob, 1.0; method = ETDRK54(), rtol = 1e-7).evaluations
            c_dp = evolve!(copy(u0), s.prob, 1.0; method = LawsonDP54(), rtol = 1e-7).evaluations
            @printf(io, "grid,%d,%d,%d,%d\n", n, c_e4, c_e5, c_dp)
        end

        # Right panel: relative energy drift over t in [0, 10] for plain vs relaxed ETDRK43.
        s = kdv_problem(129, 40.0)
        u0 = s.modes(soliton(s.x, 0.0, 1.0, 40.0))
        E0 = s.energy(u0)
        ts = collect(0.5:0.5:10.0)
        rp = evolve!(copy(u0), s.prob, 10.0; method = ETDRK43(), rtol = 1e-4, saveat = ts)
        rr = evolve!(copy(u0), s.prob, 10.0; method = Relaxation(ETDRK43()), rtol = 1e-4, saveat = ts)
        for (t, up, ur) in zip(ts, rp.samples, rr.samples)
            dp = abs(s.energy(up) - E0) / E0
            dr = abs(s.energy(ur) - E0) / E0
            ep = maximum(abs, s.field(up) .- soliton(s.x, t, 1.0, 40.0))
            @printf(io, "energy,%.4g,%.8e,%.8e,%.8e\n", t, dp, dr, ep)
        end
    end
    println("Wrote ", out)
end

generate()
