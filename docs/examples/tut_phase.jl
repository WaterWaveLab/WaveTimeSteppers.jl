# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Printf

ph_omega = [1.0, 2.0, 3.0]
ph_triad = SemilinearProblem(DiagonalLinear(-im .* ph_omega)) do rate, a, t
    rate[1] = -im * conj(a[2]) * a[3]
    rate[2] = -im * conj(a[1]) * a[3]
    rate[3] = -im * a[1] * a[2]
end
ph_a0 = [0.4 + 0.0im, 0.3 + 0.0im, 0.0 + 0.0im]
ph_invariants(a) = (abs2(a[1]) + abs2(a[3]), abs2(a[2]) + abs2(a[3]))
ph_a1 = copy(ph_a0)
ph_base = evolve!(ph_a1, ph_triad, 20.0; saveat = [10.0], rtol = 1e-9)
ph_R_triad = phase_ratio(ph_base.samples[1], ph_triad, 10.0)
ph_I0, ph_I1 = ph_invariants(ph_a0), ph_invariants(ph_a1)
@assert ph_R_triad < 1.0
@assert isapprox(ph_I1[1], ph_I0[1]; rtol = 1e-8)
@assert isapprox(ph_I1[2], ph_I0[2]; rtol = 1e-8)
@printf("triad mid-run R(10) = %.4f (< 1)\n", ph_R_triad)
@printf("Manley-Rowe drift: dI1 = %.2e  dI2 = %.2e\n",
        abs(ph_I1[1] - ph_I0[1]), abs(ph_I1[2] - ph_I0[2]))
##
ph_norm(v) = sqrt(sum(abs2, v))
function ph_bench(prob, u0, T, ref, methods)
    return map(methods) do m
        u = copy(u0)
        r = evolve!(u, prob, T; method = m, rtol = 1e-9)
        (name = string(m), evals = r.evaluations,
         relerr = ph_norm(u .- ref) / ph_norm(ref))
    end
end
ph_methods = (LawsonDP54(), GeneralizedLawson(LawsonDP54(), 1),
              ETDRK43(), ETDRK54())
ph_ref_t = copy(ph_a0)
evolve!(ph_ref_t, ph_triad, 20.0; method = LawsonDP54(), rtol = 1e-13)
ph_rows_t = ph_bench(ph_triad, ph_a0, 20.0, ph_ref_t, ph_methods)

ph_lam = -100.0 - 100.0im
ph_bound = SemilinearProblem(DiagonalLinear([ph_lam])) do rate, u, t
    rate[1] = cis(-t) + 0.1 * abs2(u[1]) * u[1]
end
ph_b0 = [inv(-im - ph_lam)]
ph_ref_b = copy(ph_b0)
evolve!(ph_ref_b, ph_bound, 5.0; method = ETDRK54(),
        rtol = 1e-14, atol = 1e-17)
ph_bmid = copy(ph_b0)
evolve!(ph_bmid, ph_bound, 2.5; method = ETDRK54(),
        rtol = 1e-12, atol = 1e-15)
ph_R_bound = phase_ratio(ph_bmid, ph_bound, 2.5)
ph_rows_b = ph_bench(ph_bound, ph_b0, 5.0, ph_ref_b, ph_methods)

@assert ph_rows_t[1].evals * 10 < ph_rows_t[3].evals
@assert all(r -> r.relerr < 1e-7, ph_rows_t)
@assert ph_R_bound > 100.0
@assert ph_rows_b[4].evals < ph_rows_b[3].evals
@assert ph_rows_b[4].relerr < ph_rows_b[3].relerr
@assert ph_rows_b[3].evals * 5 < ph_rows_b[1].evals
@assert all(r -> r.relerr < 1e-8, ph_rows_b)
@printf("Triad (R = %.2f, rtol = 1e-9):\n", ph_R_triad)
foreach(r -> @printf("  %-35s %5d calls  err = %.2e\n",
                     r.name, r.evals, r.relerr), ph_rows_t)
@printf("Bound mode (R = %.1f, rtol = 1e-9):\n", ph_R_bound)
foreach(r -> @printf("  %-35s %5d calls  err = %.2e\n",
                     r.name, r.evals, r.relerr), ph_rows_b)
##
ph_stiff = SemilinearProblem(DiagonalLinear([-1000.0])) do rate, u, t
    rate[1] = 1000.0 * cos(t) - sin(t)
end
ph_h = 0.05
ph_u_bad = [1.0]
evolve!(ph_u_bad, ph_stiff, 1.0; method = LawsonRK4(), step = ph_h)
ph_err_bad = abs(ph_u_bad[1] - cos(1.0))
ph_pred_bad = abs((ph_h / 6) * (1000.0 * cos(1.0) - sin(1.0)) - cos(1.0))

ph_driven = SemilinearProblem(DiagonalLinear([-5.0im])) do rate, u, t
    rate[1] = cos(t)
end
ph_zero_err = try
    phase_ratio([0.0 + 0.0im], ph_driven, 0.0)
    ""
catch err
    err isa ArgumentError ? sprint(showerror, err) : rethrow()
end
ph_R_start = phase_ratio([1e-3 + 0.0im], ph_driven, 0.0)
ph_u_drv = [1e-3 + 0.0im]
evolve!(ph_u_drv, ph_driven, 1.0; rtol = 1e-10)
ph_R_mid = phase_ratio(ph_u_drv, ph_driven, 1.0)

@assert ph_err_bad > 1e-2
@assert isapprox(ph_err_bad, ph_pred_bad; rtol = 1e-3)
@assert !isempty(ph_zero_err)
@assert isinf(ph_R_start) && isfinite(ph_R_mid) && ph_R_mid < 5.0
@printf("LawsonRK4 at h = %.2f: err = %.3f (hand %.3f)\n",
        ph_h, ph_err_bad, ph_pred_bad)
@printf("zero state caught: %s\n", first(split(ph_zero_err, ';')))
@printf("driven mode from rest: R(0) = %s  R(1.0) = %.3f\n",
        ph_R_start, ph_R_mid)
##
function ph_stiff_err(method, h)
    u = [1.0]
    evolve!(u, ph_stiff, 1.0; method, step = h)
    return abs(u[1] - cos(1.0))
end
ph_err_e54 = ph_stiff_err(ETDRK54(), ph_h)
ph_err_gl1 = ph_stiff_err(GeneralizedLawson(LawsonDP54(), 1), ph_h)
@assert ph_err_e54 < 1e-9 && ph_err_gl1 < 1e-2

ph_wave5 = SemilinearProblem(DiagonalLinear([3.0im])) do rate, u, t
    rate[1] = u[1]^2 * cos(t)
end
ph_exact5 = inv((1 - 3im / 8) * exp(-6im) + (3im * cos(2) + sin(2)) / 8)
function ph_gap5(h)
    u = ComplexF64[1]
    evolve!(u, ph_wave5, 2.0; method = ETDRK54(), step = h)
    return abs(u[1] - ph_exact5)
end
ph_g1, ph_g2 = ph_gap5(0.05), ph_gap5(0.025)
ph_order5 = log2(ph_g1 / ph_g2)
@assert abs(ph_order5 - 5.0) < 0.05
@printf("stiff balance h = %.2f: ETDRK54 = %.2e  GenLawson(1) = %.2e\n",
        ph_h, ph_err_e54, ph_err_gl1)
@printf("ETDRK54 order check: e(0.05) = %.2e  e(0.025) = %.2e  p = %.2f\n",
        ph_g1, ph_g2, ph_order5)
##
ph_free = SemilinearProblem((r, u, t) -> (r .= 0.0), DiagonalLinear([-3.0im]))
ph_R_free = phase_ratio([1.0 + 0.0im], ph_free, 0.0)
ph_decay!(r, u, t) = (r .= -u)
ph_def_none = evolve!([1.0], SemilinearProblem(ph_decay!, NoLinear()),
                      0.1).restart.method
ph_def_zero = evolve!([1.0], SemilinearProblem(ph_decay!,
                      DiagonalLinear([0.0])), 0.1).restart.method
@assert ph_R_free == 0.0
@assert ph_def_none == LawsonDP54()
@assert ph_def_zero == ETDRK43()
@printf("free wave R = %.1f  NoLinear -> %s  DiagonalLinear([0]) -> %s\n",
        ph_R_free, ph_def_none, ph_def_zero)
@printf("summary: triad R = %.2f -> LawsonDP54 (%d vs %d calls)\n",
        ph_R_triad, ph_rows_t[1].evals, ph_rows_t[3].evals)
@printf("summary: bound R = %.1f -> ETDRK54 (%d vs %d calls)\n",
        ph_R_bound, ph_rows_b[4].evals, ph_rows_b[1].evals)
