# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, Serialization, Printf

function lr_kdv(n, period; damping = 0.0, model = nothing)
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
    L = DiagonalLinear(im .* k .^ 3 .- damping .* k .^ 2)
    prob = SemilinearProblem(force!, L; energy = en, model)
    return (; x, k, modes, field, energy = en, prob)
end

lr_soliton(x, t, a, P) =
    [a * sech(sqrt(a / 2) * (mod(xi - 2a * t, P) - P / 2))^2 for xi in x]

lr_base = lr_kdv(129, 40.0; model = (name = :kdv, n = 129, period = 40.0))
lr_v0 = lr_soliton(lr_base.x, 0.0, 1.0, 40.0)
lr_u0 = lr_base.modes(lr_v0)
lr_E0 = lr_base.energy(lr_u0)
lr_parseval = abs(sum(abs2, lr_v0) / 129 - lr_E0)

lr_u1 = copy(lr_u0)
lr_r1 = evolve!(lr_u1, lr_base.prob, 4.0; method = ETDRK43(), rtol = 1e-6)
lr_err1 = maximum(abs, lr_base.field(lr_u1) .-
                       lr_soliton(lr_base.x, 4.0, 1.0, 40.0))
lr_dE1 = abs(lr_base.energy(lr_u1) - lr_E0) / lr_E0
@assert lr_parseval < 1e-15 && lr_err1 < 1e-6 && lr_dE1 < 1e-8
@printf("E0 = %.8f   Parseval gap = %.1e\n", lr_E0, lr_parseval)
@printf("baseline T=4: calls=%d  max_err=%.2e  dE/E=%.2e\n",
        lr_r1.evaluations, lr_err1, lr_dE1)
##
function lr_grid_calls(n)
    s = lr_kdv(n, 2π)
    u0 = s.modes(0.5 .+ 0.5 .* cos.(s.x))
    c4 = evolve!(copy(u0), s.prob, 1.0; method = ETDRK43(), rtol = 1e-7)
    c5 = evolve!(copy(u0), s.prob, 1.0; method = ETDRK54(), rtol = 1e-7)
    cd = evolve!(copy(u0), s.prob, 1.0; method = LawsonDP54(), rtol = 1e-7)
    return (n, c4.evaluations, c5.evaluations, cd.evaluations)
end

lr_grid = [lr_grid_calls(n) for n in (65, 129, 257)]
for (n, c4, c5, cd) in lr_grid
    @printf("n=%3d  ETDRK43=%5d  ETDRK54=%5d  LawsonDP54=%6d\n",
            n, c4, c5, cd)
end
@assert lr_grid[1][2] == lr_grid[2][2] == lr_grid[3][2]
@assert lr_grid[1][3] == lr_grid[2][3] == lr_grid[3][3]
@assert lr_grid[2][4] > 3 * lr_grid[1][4] && lr_grid[3][4] > 3 * lr_grid[2][4]

function lr_relax_check(method)
    u = copy(lr_u0)
    run = evolve!(u, lr_base.prob, 10.0; method, rtol = 1e-4)
    v10 = lr_soliton(lr_base.x, 10.0, 1.0, 40.0)
    dE = abs(lr_base.energy(u) - lr_E0) / lr_E0
    err = maximum(abs, lr_base.field(u) .- v10)
    return (; calls = run.evaluations, dE, err)
end

lr_plain = lr_relax_check(ETDRK43())
lr_relax = lr_relax_check(Relaxation(ETDRK43()))
@assert lr_plain.dE > 1e-7 && lr_relax.dE < 1e-13
@assert lr_relax.err < lr_plain.err
@printf("plain   T=10: calls=%4d  dE/E=%.2e  err=%.2e\n",
        lr_plain.calls, lr_plain.dE, lr_plain.err)
@printf("relaxed T=10: calls=%4d  dE/E=%.2e  err=%.2e\n",
        lr_relax.calls, lr_relax.dE, lr_relax.err)
##
function lr_expect_arg(f)
    try
        f()
        return ""
    catch err
        err isa ArgumentError ? first(split(sprint(showerror, err), '\n')) :
            rethrow()
    end
end

lr_damped = lr_kdv(65, 2π; damping = 0.05)
lr_msg_damp = lr_expect_arg() do
    u = lr_damped.modes(0.5 .+ 0.5 .* cos.(lr_damped.x))
    evolve!(u, lr_damped.prob, 1.0; method = Relaxation(ETDRK43()))
end

lr_m65 = lr_kdv(65, 2π; model = (name = :kdv, n = 65))
lr_m129 = lr_kdv(129, 2π; model = (name = :kdv, n = 129))
lr_p3 = evolve!(lr_m65.modes(0.5 .+ 0.5 .* cos.(lr_m65.x)),
                lr_m65.prob, 1.0; stop_after = 5)
lr_msg_model = lr_expect_arg() do
    evolve!(copy(lr_p3.restart.state), lr_m129.prob, lr_p3.restart)
end

lr_msg_rk = lr_expect_arg() do
    LawsonRungeKutta(nodes = (0, 1), rows = ((1,),), weights = (1//2, 1//3))
end

@assert occursin("damping", lr_msg_damp)
@assert occursin("another equation", lr_msg_model)
@assert occursin("add up to 1", lr_msg_rk)
println("damped guard: ", lr_msg_damp)
println("model guard:  ", lr_msg_model)
println("table guard:  ", lr_msg_rk)
##
function lr_make_observer(s, E0)
    max_dE = Ref(0.0)
    max_tail = Ref(0.0)
    hits = Ref(0)
    tail = (2 * length(s.k) ÷ 3):length(s.k)
    function obs(u, t)
        hits[] += 1
        max_dE[] = max(max_dE[], abs(s.energy(u) - E0) / E0)
        max_tail[] = max(max_tail[], maximum(abs, @view u[tail]))
    end
    return obs, (; max_dE, max_tail, hits)
end

lr_obs_full, lr_st_full = lr_make_observer(lr_base, lr_E0)
lr_u_full = copy(lr_u0)
lr_full = evolve!(lr_u_full, lr_base.prob, 5.0; method = ETDRK54(),
                  rtol = 1e-5, saveat = [2.0, 4.0], observe = lr_obs_full)

lr_obs_res, lr_st_res = lr_make_observer(lr_base, lr_E0)
lr_u_p1 = copy(lr_u0)
lr_part1 = evolve!(lr_u_p1, lr_base.prob, 5.0; method = ETDRK54(),
                   rtol = 1e-5, saveat = [2.0, 4.0], observe = lr_obs_res,
                   stop_after = 8)
lr_dir = mktempdir()
lr_file = joinpath(lr_dir, "kdv.restart")
serialize(lr_file, lr_part1.restart)
lr_loaded = deserialize(lr_file)
rm(lr_dir; recursive = true)

lr_u_res = copy(lr_loaded.state)
lr_part2 = evolve!(lr_u_res, lr_base.prob, lr_loaded; observe = lr_obs_res)
lr_samples = vcat(lr_part1.samples, lr_part2.samples)
lr_times = vcat(lr_part1.sample_times, lr_part2.sample_times)

@assert lr_u_res == lr_u_full && lr_samples == lr_full.samples
@assert lr_times == lr_full.sample_times
@assert lr_st_res.hits[] == lr_st_full.hits[]
@assert lr_st_res.max_dE[] == lr_st_full.max_dE[]
@assert lr_st_res.max_tail[] == lr_st_full.max_tail[]

lr_stp = lr_part2.stepper
lr_t_end = current_time(lr_stp)
lr_t_mid = lr_t_end - lr_stp.last_step / 2
lr_u_mid = similar(lr_u_res)
interpolate!(lr_u_mid, lr_stp, lr_t_mid)
lr_mid_err = maximum(abs, lr_base.field(lr_u_mid) .-
                          lr_soliton(lr_base.x, lr_t_mid, 1.0, 40.0))
@assert current_time(lr_stp) == lr_t_end && lr_mid_err < 1e-7
@printf("pause t=%.4f  exact bit match=%s  samples=%d  obs=%d\n",
        lr_part1.time, lr_u_res == lr_u_full, length(lr_samples),
        lr_st_res.hits[])
@printf("max dE/E=%.2e  max tail=%.2e  interp err=%.2e\n",
        lr_st_res.max_dE[], lr_st_res.max_tail[], lr_mid_err)
##
function lr_pair_experiment()
    n = 65
    x = (0:n-1) .* (2π / n)
    j = 0:(n ÷ 2)
    k = Float64.(j)
    keep = 4 .* j .< n
    modes(v) = keep .* (rfft(v) ./ n)
    field(u) = irfft(n .* u, n)
    G = k .* tanh.(k)
    function H((η, ψ))
        pot = abs2(η[1]) + 2 * sum(abs2, @view η[2:end])
        kin = G[1] * abs2(ψ[1]) +
              2 * sum(G[i] * abs2(ψ[i]) for i in 2:length(ψ))
        return 0.5 * (pot + kin) + 0.25 * sum(v -> v^4, field(η)) / n
    end
    function restoring!(rate, (η, ψ), t)
        fill!(rate[1], 0)
        rate[2] .= .-modes(field(η) .^ 3)
    end
    prob = SemilinearProblem(restoring!, PairLinear(0, G, -1, 0); energy = H)
    η0 = modes(0.25 .* cos.(x) .+ 0.08 .* cos.(2 .* x))
    ψ0 = zero(η0)
    H0 = H((η0, ψ0))
    p1, p2 = (copy(η0), copy(ψ0)), (copy(η0), copy(ψ0))
    evolve!(p1, prob, 20.0; method = LawsonDP54(), rtol = 1e-4)
    evolve!(p2, prob, 20.0; method = Relaxation(LawsonDP54()), rtol = 1e-4)
    return (; H0, dH_plain = abs(H(p1) - H0) / H0,
              dH_relax = abs(H(p2) - H0) / H0)
end

lr_pair = lr_pair_experiment()
@assert lr_pair.dH_plain > 1e-6 && lr_pair.dH_relax < 1e-13

lr_heun = LawsonRungeKutta(nodes = (0, 1), rows = ((1,),),
                           weights = (1//2, 1//2), companion = (1, 0))
@assert method_order(lr_heun) == 2 && has_error_estimate(lr_heun)
@printf("PairLinear H0=%.6f  plain dH/H=%.2e  relaxed dH/H=%.2e\n",
        lr_pair.H0, lr_pair.dH_plain, lr_pair.dH_relax)
@printf("custom Heun-Euler: order=%d  has_error_estimate=%s\n",
        method_order(lr_heun), has_error_estimate(lr_heun))
