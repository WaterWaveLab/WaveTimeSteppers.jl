# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Printf

function im_steps(p, method, u0, h, n = 1)
    u = copy(u0)
    s = TimeStepper(p, u; method)
    for j in 1:n
        step!(u, s, h)
    end
    return u
end
function im_upwind!(r, u, t)
    r[1] = u[end] - u[1]
    for j in 2:length(u)
        r[j] = u[j-1] - u[j]
    end
end
im_front = SemilinearProblem(im_upwind!)
im_pulse = [1.0; zeros(7)]
for im_m in (SSPRK33(), SSPRK104(), ClassicalRK4())
    im_u = im_steps(im_front, im_m, im_pulse, 1.0)
    @assert minimum(im_u) >= 0 && sum(im_u) ≈ 1
    @printf("%-14s  h = 1  first cell = %.6f  mass = %.6f\n",
            nameof(typeof(im_m)), im_u[1], sum(im_u))
end

im_zero!(r, u, t) = fill!(r, 0)
im_matrix = MatrixLinear(500.0 .* [-1 1; 1 -1])
function im_apply!(r, u)
    d = 500 * (u[2] - u[1])
    r[1], r[2] = d, -d
end
function im_solve!(r, b, α)
    iszero(α) && return copyto!(r, b)
    iszero(1 + 1000α) && throw(DomainError(α))
    s, d = b[1] + b[2], (b[1] - b[2]) / (1 + 1000α)
    r[1], r[2] = (s + d)/2, (s - d)/2
end
im_operator = OperatorLinear(im_apply!, im_solve!)
im_diffuse(L, m) = im_steps(SemilinearProblem(im_zero!, L), m,
                            [1.0, 0.0], 1/16, 8)
for im_m in (IMEXARS443(), IMEXSBDF(4))
    im_a = im_diffuse(im_matrix, im_m)
    im_b = im_diffuse(im_operator, im_m)
    @assert maximum(abs, im_a - im_b) < 1e-12 && sum(im_a) ≈ 1
    @assert maximum(abs, im_a .- 0.5) < 1e-6
    @printf("%-14s  first cell after diffusion = %.9f\n", im_m, im_a[1])
end
##
function im_balance(k)
    SemilinearProblem(DiagonalLinear(-k)) do r, u, t
        r[1] = k * cos(t) - sin(t)
    end
end
im_stiff = im_balance(1000.0)
im_error(p, m, n) = abs(only(im_steps(p, m, [1.0], 1/n, n)) - cos(1.0))
function im_refine(p, m, label)
    a, b = im_error(p, m, 16), im_error(p, m, 32)
    order = log2(a/b)
    @printf("%-15s  %.3e  %.3e  %.2f\n", label, a, b, order)
    return order
end
@printf("Method           h = 1/16   h = 1/32   slope\n")
@assert 1 < im_refine(im_stiff, IMEXARS222(), "ARS222") < 1.5
@assert 1 < im_refine(im_stiff, IMEXARS443(), "ARS443") < 1.5
@assert 4 < im_refine(im_stiff, IMEXSBDF(4), "SBDF4") < 4.2
@assert 4 < im_refine(im_stiff, LaguerreStep(4), "Laguerre 4") < 5.2
im_fast = im_balance(1e6)
@assert 4 < im_refine(im_fast, LaguerreStep(4), "Laguerre 4, 1e6") < 5.2

function im_decay(m)
    p = SemilinearProblem(im_zero!, DiagonalLinear(-1000.0))
    u = [1.0]
    s = TimeStepper(p, u; method = m)
    step!(u, s, 1/16)
    u1 = u[1]
    step!(u, s, 1/16)
    return u[1] / u1
end
im_ars, im_cn = im_decay(IMEXARS443()), im_decay(IMEXCNAB())
@assert abs(im_ars) < 0.04 && im_cn ≈ -121/129
@printf("Second-step multipliers   ARS443 = %.6f  CNAB = %.6f\n",
        im_ars, im_cn)
##
im_rk = im_steps(im_front, ClassicalRK4(), im_pulse, 1.5)
im_ssp = im_steps(im_front, SSPRK104(), im_pulse, 1.5)
@assert minimum(im_rk) ≈ 1.5^3 * (1 - 1.5) / 6
@assert minimum(im_ssp) > 0 && sum(im_ssp) ≈ 1
im_limit = im_steps(im_front, SSPRK104(), im_pulse, 6.0)
@assert minimum(im_limit) >= 0 && sum(im_limit) ≈ 1
@printf("Minimum at h = 1.5   RK4 = %.5f  SSPRK104 = %.6f\n",
        minimum(im_rk), minimum(im_ssp))

function im_gain(m, y = 1/5)
    p = SemilinearProblem(im_zero!, DiagonalLinear(im * y))
    return abs(only(im_steps(p, m, ComplexF64[1], 1.0)))
end
im_roots = WaveTimeSteppers.laguerre_zeros(Float64, 3)
im_bad = im_gain(LaguerreStep(3; gamma = inv(im_roots[1])))
@assert 1.00216 < im_bad < 1.00217
@printf("Smallest zero of L3   gain = %.8f\n", im_bad)

im_message = try
    TimeStepper(SemilinearProblem(im_zero!, im_matrix), [1.0, 0.0];
                method = ETDRK43())
    ""
catch err
    err isa ArgumentError || rethrow()
    sprint(showerror, err)
end
for im_word in ("MatrixLinear", "IMEX", "LaguerreStep", "SDC", "GaussLegendre")
    @assert occursin(im_word, im_message)
end
@printf("MatrixLinear with ETDRK43 raised ArgumentError.\n")
@printf("%s.\n", uppercasefirst(last(split(im_message, "; "))))
##
im_g3, im_g4 = im_gain(LaguerreStep(3)), im_gain(LaguerreStep(4))
@assert 0 < im_g3 < im_g4 < 1
@assert im_gain(LaguerreStep(3; gamma = inv(im_roots[2]))) ≈ im_g3
@printf("Default gains   Laguerre 3 = %.8f  Laguerre 4 = %.8f\n", im_g3, im_g4)

im_turn!(r, u, t) = (r[1] = im * abs2(u[1]) * u[1])
function im_midpoint(n)
    u = ComplexF64[1]
    p = SemilinearProblem(im_turn!)
    s = TimeStepper(p, u; method = ImplicitMidpoint())
    for j in 1:n
        step!(u, s, 8/n)
        @assert abs(abs2(u[1]) - 1) < 1e-12
    end
    return abs(u[1] - cis(8.0))
end
im_e1, im_e2 = im_midpoint(128), im_midpoint(256)
@assert 3.9 < im_e1 / im_e2 < 4.1
@printf("Squared amplitude drift < 1e-12 at every step\n")
@printf("Midpoint errors at t = 8   %.3e  %.3e\n", im_e1, im_e2)
##
im_full = [1.0]
im_bdf = IMEXSBDF(4)
evolve!(im_full, im_stiff, 1.0; method = im_bdf, step = 1/32)
im_pause = evolve!([1.0], im_stiff, 1.0; method = im_bdf,
                   step = 1/32, stop_after = 31).restart
@assert im_pause isa EvolutionRestart
im_resumed = copy(im_pause.state)
evolve!(im_resumed, im_stiff, im_pause)
@assert reinterpret(UInt64, im_resumed) == reinterpret(UInt64, im_full)

im_cold = copy(im_pause.state)
im_fresh = TimeStepper(im_stiff, im_cold; method = im_bdf, start_time = 31/32)
step!(im_cold, im_fresh, 1/32)
@assert abs(im_cold[1] - cos(1.0)) > 100 * abs(im_full[1] - cos(1.0))
@printf("SBDF4 restart matches bit for bit at %.12f\n", im_full[1])
@printf("Final error without history = %.3e\n", abs(im_cold[1] - cos(1.0)))
