# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Keep the initial data, reference solutions and numerical settings in the tutorial scripts.
using WaveTimeSteppers, LinearAlgebra, Random

const data = joinpath(@__DIR__, "..", "data", "frames")
mkpath(data)
function table(f, name, header)
    open(joinpath(data, name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        f((args...) -> println(io, join(args, ',')))
    end
end

# Run the same complete example blocks as the web pages, including their assertions.
function examples(name, count)
    path = joinpath(@__DIR__, "..", "examples", "tut_" * name * ".jl")
    blocks = split(read(path, String), r"(?m)^##\s*$")
    @assert length(blocks) == 5
    include_string(Main, join(blocks[1:count], "\n"), path)
end

examples("phase", 1)
table("triad", "time,action1,action2,action3") do row
    r = evolve!(copy(ph_a0), ph_triad, 20.0; saveat=0:0.125:20, rtol=1e-9)
    for (t, a) in zip(r.sample_times, r.samples)
        @assert maximum(abs, ph_invariants(a) .- ph_I0) < 1e-8
        row(t, abs2.(a)...)
    end
end

examples("hidden", 2)
table("turn", "time,real,imag") do row
    ts = range(0, 2π/hd_omega; length=129)
    r = evolve!(ComplexF64[1], hd_lin_prob, last(ts); saveat=ts, rtol=1e-6)
    for (t, a) in zip(r.sample_times, r.samples)
        row(t, real(only(a)), imag(only(a)))
    end
end
# Each horizon starts a fresh adaptive run. Requesting intermediate output on
# one accepted step would test the interpolant instead of the endpoint.
table("damping", "horizon,linear,hidden") do row
    row(0, 1, 1)
    for t in 0.5:0.5:hd_T
        a, b = ComplexF64[1], ComplexF64[1]
        evolve!(a, hd_lin_prob, t; rtol=1e-6)
        evolve!(b, hd_damp_prob, t; method=DingKang43(), rtol=1e-6)
        @assert abs(only(a) - cis(hd_omega*t)*exp(hd_mu*t)) < 1e-12
        t == hd_T && @assert abs(only(b)) ≈ hd_rows[1].amp
        row(t, abs(only(a)), abs(only(b)))
    end
end

examples("longrun", 1)
table("pulse", "time,x,u") do row
    r = evolve!(copy(lr_u0), lr_base.prob, 10.0; method=ETDRK43(), rtol=1e-4, saveat=0:0.2:10)
    for (t, u) in zip(r.sample_times, r.samples)
        v = lr_base.field(u)
        @assert maximum(abs, v .- lr_soliton(lr_base.x, t, 1.0, 40.0)) < 2e-5
        for (x, a) in zip(lr_base.x, v)
            row(t, x, a)
        end
    end
end

examples("stochastic_precision", 1)
table("paths", "time,action1,action2,action3") do row
    u = zeros(ComplexF64, length(sp_u1))
    r = evolve!(u, sp_mode, 4.0; step=0.25, saveat=0:0.25:4, rng=Xoshiro(42))
    @assert u == sp_u1
    for (t, a) in zip(r.sample_times, r.samples)
        row(t, abs2.(a[1:3])...)
    end
end
table("ensemble", "action") do row
    foreach(row, abs2.(sp_u1))
end

examples("imex_ssp", 1)
table("transport", "step,cell,initial,ssp,rk4") do row
    for h in 0.25:1/32:1.5
        ssp = im_steps(im_front, SSPRK104(), im_pulse, h)
        rk = im_steps(im_front, ClassicalRK4(), im_pulse, h)
        @assert sum(ssp) ≈ 1 && sum(rk) ≈ 1 && minimum(ssp) >= 0
        h == 1.5 && @assert minimum(rk) < 0
        for j in eachindex(im_pulse)
            row(h, j, im_pulse[j], ssp[j], rk[j])
        end
    end
end

examples("geometric", 1)
table("kepler", "step,q1,q2,p1,p2,energy_change") do row
    u = map(copy, gm_start)
    s = TimeStepper(gm_problem(ClassicalRK4()), u; method=ClassicalRK4())
    for j in 0:6400
        j > 0 && step!(u, s, 2π/64)
        drift = (gm_H(u...) + 0.5)/0.5
        row(j, u[1]..., u[2]..., drift)
        j == 6400 && @assert drift < -0.2
    end
end

examples("lie_highorder", 2)
table("body", "time,L1,L2,L3") do row
    Q = lh_eye(3)
    s = TimeStepper(lh_group, Q; method=RKMK4())
    for j in 0:16
        j > 0 && step!(Q, s, 1/16)
        L = Q * lh_P
        @assert abs(dot(L,L) - 6) < 1e-13
        row(j/16, L...)
    end
end
table("exchange", "time,exact1,exact2,computed1,computed2") do row
    y = ComplexF64[1, 0]
    s = TimeStepper(lh_wave, y; method=Magnus2())
    for j in 0:48
        t = j/48
        # Only the sixteen accepted endpoints (plus the start) carry numerical markers.
        at_node = j % 3 == 0
        at_node && j > 0 && step!(y, s, 1/16)
        @assert abs(norm(y)-1) < 1e-14
        row(t, cos(t)^2, sin(t)^2, (at_node ? abs2.(y) : (NaN, NaN))...)
    end
    @assert norm(y - lh_exact) ≈ lh_errors[1]
end
