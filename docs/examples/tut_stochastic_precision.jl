# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, DoubleFloats, Random, Printf

sp_zero!(rate, u, t) = fill!(rate, 0)
sp_mode = SemilinearProblem(sp_zero!, DiagonalLinear(-0.5 - 2.0im);
                            noise = WhiteNoise(1.0))
sp_u1 = zeros(ComplexF64, 4096)
sp_run1 = evolve!(sp_u1, sp_mode, 4.0; step = 0.25,
                  saveat = [1.0, 2.0, 4.0], rng = Xoshiro(42))
function sp_check_noise(run)
    for (t, v) in zip(run.sample_times, run.samples)
        ms = sum(abs2, v) / length(v)
        ex = -expm1(-t)
        se = ex / sqrt(length(v))
        z = (ms - ex) / se
        @assert abs(z) <= 3.0
        @printf("t = %.1f  mean|u|^2 = %.5f  exact = %.5f  z = %+.2f\n",
                t, ms, ex, z)
    end
end
sp_check_noise(sp_run1)
##
sp_osc = SemilinearProblem(DiagonalLinear(3im)) do r, u, t
    r[1] = u[1]^2 * cos(t)
end
function sp_exact_osc(t::T) where {T}
    a = Complex{T}(0, T(3) / T(8))
    b = T(1) / T(8)
    inv((one(T) - a) * exp(Complex{T}(0, -T(3) * t)) + a * cos(t) + b * sin(t))
end
sp_ref = sp_exact_osc(Double64(2))
function sp_ladder(prob, ref, ns)
    rows = map(ns) do n
        es = map((Float32, Float64, Double64)) do T
            u = Complex{T}[1]
            evolve!(u, prob, T(2); method = ETDRK54(), step = one(T) / T(n))
            Float64(abs(Complex{Double64}(u[1]) - ref))
        end
        @printf("h = 1/%-4d  F32 = %.2e  F64 = %.2e  D64 = %.2e\n", n, es...)
        es
    end
    slope = log2(rows[end-1][3] / rows[end][3])
    @assert maximum(r -> r[1], rows) > 1e-6 && minimum(r -> r[2], rows) < 1e-14
    @assert rows[end][3] < 1e-16 && abs(slope - 5.0) < 0.05
    @printf("Double64 order = %.2f\n", slope)
end
sp_ladder(sp_osc, sp_ref, (16, 32, 64, 128, 256, 512, 1024))
sp_const = SemilinearProblem((r, u, t) -> fill!(r, 1.0f0 + 2.0f0im),
                             DiagonalLinear(ComplexF32[-10.0f0 + 25.0f0im]))
sp_uc = ComplexF32[1]
sp_sc = TimeStepper(sp_const, sp_uc; method = ETDRK54())
adaptive_step!(sp_uc, sp_sc, 0.25f0; rtol = 1.0f0, atol = 1.0f0)
@assert abs(sp_sc.estimate[1]) === 0.0f0
println("ETDRK54 Float32 constant-force defect = ", abs(sp_sc.estimate[1]))
##
function sp_catch_arg(f)
    try
        f()
        return ""
    catch err
        err isa ArgumentError || rethrow()
        return first(split(sprint(showerror, err), '\n'))
    end
end
sp_mode_e = SemilinearProblem(sp_zero!, DiagonalLinear(-0.5 - 2.0im);
                              noise = WhiteNoise(1.0),
                              energy = u -> sum(abs2, u))
sp_msgs = (
    ("adaptive",   sp_catch_arg(() -> evolve!(zeros(ComplexF64, 8), sp_mode,
                                              1.0; rtol = 1e-4))),
    ("relaxation", sp_catch_arg(() -> evolve!(zeros(ComplexF64, 8), sp_mode_e,
                                              1.0; step = 0.25,
                                              method = Relaxation(ETDRK4())))),
    ("mid-step",   sp_catch_arg(() -> evolve!(zeros(ComplexF64, 8), sp_mode,
                                              1.0; step = 0.25,
                                              saveat = [0.1]))),
    ("backward",   sp_catch_arg(() -> evolve!(zeros(ComplexF64, 8), sp_mode,
                                              (1.0, 0.0); step = 0.25))),
)
function sp_report_guards(msgs)
    for (tag, msg) in msgs
        @assert !isempty(msg)
        println(tag, ": ", msg)
    end
end
sp_report_guards(sp_msgs)
##
sp_k = Float64.(0:127) ./ 128
sp_diag = SemilinearProblem((r, u, t) -> (@. r = -im * abs2(u) * u),
                            DiagonalLinear(-0.01 .* sp_k .- im .* sp_k))
function sp_loop_one(prob, method)
    u = fill(ComplexF64(0.1), 128)
    stepper = TimeStepper(prob, u; method)
    step!(u, stepper, 0.05)
    bytes = @allocated step!(u, stepper, 0.05)
    for _ in 3:20
        step!(u, stepper, 0.05)
    end
    @assert bytes == 0 && current_time(stepper) == 1.0
    @printf("%-12s  alloc = %d B  t = %.1f\n",
            string(method), bytes, current_time(stepper))
end
foreach(m -> sp_loop_one(sp_diag, m), (ETDRK43(), ETDRK54(), LawsonDP54()))
sp_ud = Complex{Double64}[1]
sp_rund = evolve!(sp_ud, sp_osc, Double64(2);
                  method = LawsonVerner(9), rtol = Double64(1e-24))
sp_errd = Float64(abs(sp_ud[1] - sp_ref))
@assert sp_errd < 1e-21
@printf("Double64 adaptive: steps = %d  err = %.2e\n",
        sp_rund.accepted, sp_errd)
##
sp_rev = SemilinearProblem((r, u, t) -> (@. r = im * abs2(u) * u),
                           DiagonalLinear(-2.0im))
sp_ur = ComplexF64[1.0]
evolve!(sp_ur, sp_rev, (0.0, 2.0); method = ETDRK54(), rtol = 1e-11)
evolve!(sp_ur, sp_rev, (2.0, 0.0); method = ETDRK54(), rtol = 1e-11)
sp_rev_err = abs(sp_ur[1] - 1.0)
@assert sp_rev_err < 1e-9
@printf("Time-reversal error = %.2e\n", sp_rev_err)

sp_pzero!(r, u, t) = (fill!(r[1], 0); fill!(r[2], 0))
sp_pair = SemilinearProblem(sp_pzero!, PairLinear(0.0, 1.0, -1.0, 0.0);
                            noise = WhiteNoise(0.0, 1.0))
sp_up = (zeros(ComplexF64, 4096), zeros(ComplexF64, 4096))
evolve!(sp_up, sp_pair, 2.0; step = 0.25, rng = Xoshiro(7))
sp_m1 = sum(abs2, sp_up[1]) / 4096
sp_m2 = sum(abs2, sp_up[2]) / 4096
sp_e1 = 1.0 - sin(4.0) / 4
sp_e2 = 1.0 + sin(4.0) / 4
@assert sp_m1 > 0.5 && abs(sp_m1 - sp_e1) <= 3 * sp_e1 / 64
@assert abs(sp_m2 - sp_e2) <= 3 * sp_e2 / 64
@printf("Pair noise: <|eta|^2> = %.4f (exact %.4f)  <|psi|^2> = %.4f\n",
        sp_m1, sp_e1, sp_m2)
