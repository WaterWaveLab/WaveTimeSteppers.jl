# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Printf

hd_omega, hd_mu, hd_T = 200.0, -0.01, 20.0
hd_exact = cis(hd_omega * hd_T) * exp(hd_mu * hd_T)
hd_loss = 100 * (1 - abs(hd_exact))
hd_zero!(r, u, t) = fill!(r, 0)
hd_lin_prob = SemilinearProblem(hd_zero!,
                                DiagonalLinear([hd_mu + hd_omega * im]))
hd_u_lin = ComplexF64[1]
hd_lin_run = evolve!(hd_u_lin, hd_lin_prob, hd_T; rtol = 1e-6)
hd_lin_err = abs(hd_u_lin[1] - hd_exact) / abs(hd_exact)
@assert hd_lin_err < 1e-13 && hd_lin_run.accepted == 1
@printf("exact |u(20)| = %.6f  damping loss = %.2f%%\n",
        abs(hd_exact), hd_loss)
@printf("linear L baseline: relerr = %.2e  steps = %d  evals = %d\n",
        hd_lin_err, hd_lin_run.accepted, hd_lin_run.evaluations)
##
hd_damp!(r, u, t) = (r[1] = hd_mu * u[1])
hd_damp_prob = SemilinearProblem(hd_damp!, DiagonalLinear([hd_omega * im]))
function hd_run_damped(method)
    u = ComplexF64[1]
    run = evolve!(u, hd_damp_prob, hd_T; method, rtol = 1e-6)
    err = abs(u[1] - hd_exact) / abs(hd_exact)
    return (name = string(method), amp = abs(u[1]), err = err,
            evals = run.evaluations)
end
hd_rows = map(hd_run_damped,
              (DingKang43(), ETDRK43(), ETDRK54FSAL(), ETDRK54()))
for hd_r in hd_rows
    @printf("%-14s |u| = %.6f  relerr = %.2e  evals = %5d\n",
            hd_r.name, hd_r.amp, hd_r.err, hd_r.evals)
end
function hd_hi_est(method)
    p = SemilinearProblem(hd_damp!, DiagonalLinear([1e4im]))
    u = ComplexF64[1]
    st = TimeStepper(p, u; method)
    adaptive_step!(u, st, 1.0; rtol = 1e6, atol = 1e6)
    return abs(st.estimate[1])
end
hd_hi43, hd_hi54 = hd_hi_est(ETDRK43()), hd_hi_est(ETDRK54())
@assert hd_rows[1].err > 0.15
@assert hd_rows[2].err < 1e-3 && hd_rows[4].err < 1e-6
@assert hd_hi54 > 1e-2 && hd_hi54 > 1e4 * hd_hi43
@printf("ω = 1e4, h = 1 |est|: ETDRK43 = %.2e  ETDRK54 = %.2e\n",
        hd_hi43, hd_hi54)
##
hd_td_prob = SemilinearProblem((r, u, t) -> (r[1] = cos(t)),
                               DiagonalLinear([-1.0]))
hd_td_msg = try
    evolve!([1.0], hd_td_prob, 2.0; method = DingKang43(), rtol = 1e-6)
    ""
catch err
    err isa ArgumentError ? sprint(showerror, err) : rethrow()
end
@assert !isempty(hd_td_msg)
@printf("time-dependent caught: %s.\n", first(split(hd_td_msg, ". ")))

hd_drv_prob = SemilinearProblem(DiagonalLinear([1.0im, 8.0im])) do r, u, t
    r[1] = 0
    r[2] = -6im * u[1]^2
end
hd_drv_exact = [cis(5.0), cis(10.0)]
hd_drv_u = ComplexF64[1, 1]
hd_drv_dk = evolve!(hd_drv_u, hd_drv_prob, 5.0;
                    method = DingKang43(), rtol = 1e-9)
hd_drv_rel = sqrt(sum(abs2, hd_drv_u .- hd_drv_exact) /
                  sum(abs2, hd_drv_exact))
hd_drv_errb = abs(hd_drv_u[2] - hd_drv_exact[2])
@assert hd_drv_errb > 0.5 && hd_drv_dk.rejected == 0
@printf("driven DingKang43: relerr = %.3f  |b-b_ex| = %.3f  rej = %d\n",
        hd_drv_rel, hd_drv_errb, hd_drv_dk.rejected)

hd_theta1 = 8.986818915818127
function hd_rot_prob(θ)
    return SemilinearProblem((r, u, t) -> (r[1] = cis(θ * t)),
                             DiagonalLinear([θ * im]))
end
function hd_rot_one(θ, method)
    u = ComplexF64[1]
    st = TimeStepper(hd_rot_prob(θ), u; method)
    adaptive_step!(u, st, 1.0; rtol = 1e6, atol = 1e6)
    return (err = abs(u[1] - 2 * cis(θ)), est = abs(st.estimate[1]))
end
hd_r1_f = hd_rot_one(hd_theta1, ETDRK54FSAL())
hd_r1_c = hd_rot_one(hd_theta1, ETDRK54())
hd_r2_f = hd_rot_one(8π, ETDRK54FSAL())
hd_r2_c = hd_rot_one(8π, ETDRK54())
@assert hd_r1_f.err > 0.5 && hd_r1_f.est < 1e-14 && hd_r1_c.est > 10
@assert hd_r2_f.err > 0.5 && hd_r2_f.est < 1e-14 && hd_r2_c.est > 9
@printf("θ₁ = %.4f: FSAL err=%.3f est=%.1e | ETDRK54 est=%.2f\n",
        hd_theta1, hd_r1_f.err, hd_r1_f.est, hd_r1_c.est)
@printf("8π = %.4f: FSAL err=%.3f est=%.1e | ETDRK54 est=%.2f\n",
        8π, hd_r2_f.err, hd_r2_f.est, hd_r2_c.est)
##
hd_dp_row = hd_run_damped(LawsonDP54())
@assert hd_lin_err < 1e-13 && hd_dp_row.err < 1e-6 && hd_dp_row.evals < 50
@printf("damped recovery: L-part %.1e (%d ev) | LawsonDP54 %.2e (%d ev)\n",
        hd_lin_err, hd_lin_run.evaluations, hd_dp_row.err, hd_dp_row.evals)

function hd_run_driven(method)
    u = ComplexF64[1, 1]
    run = evolve!(u, hd_drv_prob, 5.0; method, rtol = 1e-9)
    rel = sqrt(sum(abs2, u .- hd_drv_exact) / sum(abs2, hd_drv_exact))
    return (err = rel, evals = run.evaluations)
end
hd_drv43, hd_drv54 = hd_run_driven(ETDRK43()), hd_run_driven(ETDRK54())
@assert hd_drv43.err < 1e-7 && hd_drv54.err < 1e-7
@printf("driven recovery: ETDRK43 %.2e (%d ev) | ETDRK54 %.2e (%d ev)\n",
        hd_drv43.err, hd_drv43.evals, hd_drv54.err, hd_drv54.evals)

function hd_run_rot(θ, method)
    u = ComplexF64[1]
    run = evolve!(u, hd_rot_prob(θ), 1.0; method, rtol = 1e-8,
                  first_step = 1.0)
    return (err = abs(u[1] - 2 * cis(θ)), evals = run.evaluations)
end
hd_rec1 = hd_run_rot(hd_theta1, ETDRK54())
hd_rec2 = hd_run_rot(8π, ETDRK54())
@assert hd_rec1.err < 1e-6 && hd_rec2.err < 1e-6
@printf("rot recovery (ETDRK54): θ₁ %.2e (%d ev) | 8π %.2e (%d ev)\n",
        hd_rec1.err, hd_rec1.evals, hd_rec2.err, hd_rec2.evals)
##
hd_x0 = 15.308216162205856
hd_cos_prob = SemilinearProblem((r, u, t) -> (r[1] = cos(hd_x0 * t)))
hd_cos_exact = 1.0 + sin(hd_x0) / hd_x0
hd_u_c1 = [1.0]
hd_st_c1 = TimeStepper(hd_cos_prob, hd_u_c1; method = ETDRK54())
adaptive_step!(hd_u_c1, hd_st_c1, 1.0; rtol = 1e6, atol = 1e6)
hd_c1_err = abs(hd_u_c1[1] - hd_cos_exact)
hd_c1_est = abs(hd_st_c1.estimate[1])
hd_u_c2 = [1.0]
hd_c2_run = evolve!(hd_u_c2, hd_cos_prob, 1.0; method = ETDRK54(),
                    rtol = 1e-8, max_step = 0.2)
hd_c2_err = abs(hd_u_c2[1] - hd_cos_exact)
@assert hd_c1_err > 0.1 && hd_c1_est < 1e-13 && hd_c2_err < 1e-7
@printf("cosine x₀ = %.6f (period %.3f): h=1 err=%.4f est=%.1e\n",
        hd_x0, 2π / hd_x0, hd_c1_err, hd_c1_est)
@printf("capped max_step = 0.2: err = %.2e  steps = %d  evals = %d\n",
        hd_c2_err, hd_c2_run.accepted, hd_c2_run.evaluations)
