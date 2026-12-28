# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, DoubleFloats, Random, Printf

function exact_osc(t::T) where {T}
    a = Complex{T}(0, T(3) / T(8))
    b = T(1) / T(8)
    return inv((one(T) - a) * exp(Complex{T}(0, -T(3) * t)) +
               a * cos(t) + b * sin(t))
end

function generate_csv()
    osc = SemilinearProblem(DiagonalLinear(3im)) do r, u, t
        r[1] = u[1]^2 * cos(t)
    end
    ref = setprecision(BigFloat, 256) do
        exact_osc(BigFloat(2))
    end

    prec_rows = Tuple{Float64,Float64,Float64,Float64}[]
    for n in (4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768)
        errs = map((Float32, Float64, Double64)) do T
            u = Complex{T}[1]
            evolve!(u, osc, T(2); method = ETDRK54(), step = one(T) / T(n))
            Float64(abs(Complex{BigFloat}(u[1]) - ref))
        end
        push!(prec_rows, (1.0 / n, errs[1], errs[2], errs[3]))
    end

    mode = SemilinearProblem((r, u, t) -> fill!(r, 0),
                             DiagonalLinear(-0.5 - 2.0im);
                             noise = WhiteNoise(1.0))
    n_ens = 4096
    u_ens = zeros(ComplexF64, n_ens)
    ts = collect(0.0:0.25:4.0)
    run = evolve!(u_ens, mode, 4.0; step = 0.25, saveat = ts, rng = Xoshiro(42))
    noise_rows = Tuple{Float64,Float64,Float64,Float64}[]
    for (t, v) in zip(run.sample_times, run.samples)
        ms = sum(abs2, v) / n_ens
        ex = -expm1(-t)
        se = ex / sqrt(n_ens)
        push!(noise_rows, (t, ms, ex, se))
    end

    out_dir = joinpath(@__DIR__, "..", "data")
    mkpath(out_dir)
    out_path = joinpath(out_dir, "tut_stochastic_precision.csv")
    open(out_path, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "section,x,y1,y2,y3")
        for (h, e32, e64, ed64) in prec_rows
            @printf(io, "prec,%.10g,%.10g,%.10g,%.10g\n", h, e32, e64, ed64)
        end
        for (t, ms, ex, se) in noise_rows
            @printf(io, "noise,%.10g,%.10g,%.10g,%.10g\n", t, ms, ex, se)
        end
    end
    return out_path
end

generate_csv()
