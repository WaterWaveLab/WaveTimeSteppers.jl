# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, LinearAlgebra, Printf

# Follow the inverse attitude Q, from space to body coordinates.
lh_P, lh_I = [1.0, 2, -1], [2.0, 3, 4]
lh_spin!(S, Q, t) = copyto!(S, -hat_so3((Q * lh_P) ./ lh_I))
lh_group = LieGroupProblem(lh_spin!)
lh_flat = SemilinearProblem() do dQ, Q, t
    mul!(dQ, lh_spin!(similar(Q), Q, t), Q)
end
lh_eye(n, k=n) = Matrix{Float64}(I, n, k)
@assert vee_so3(hat_so3(lh_P)) == lh_P
function lh_trace(u, problem, method, defect)
    s = TimeStepper(problem, u; method)
    [defect(step!(u, s, 1/16)) for j in 1:16]
end
function lh_body(problem, method)
    Q = lh_eye(3)
    drift = lh_trace(Q, problem, method, orthogonality_error)
    L = Q * lh_P
    @printf("%s  defect %.2e  |L|² %.12f\n", method, last(drift), dot(L,L))
    if method isa ClassicalRK4
        @assert last(drift) > 1e-10
    else
        @assert maximum(drift) < 1e-14 && abs(det(Q) - 1) < 1e-14
        @assert abs(dot(L,L) - 6) < 1e-13
    end
    drift
end
lh_exp = lh_body(lh_group, RKMK4())
lh_cay = lh_body(lh_group, RKMK4(retract = :cayley))
lh_rk = lh_body(lh_flat, ClassicalRK4())
##
# The exact two-mode wave is (exp(-it) cos(t), exp(it) sin(t)).
lh_wave = LinearNonautonomousProblem() do A, t
    A[1,1], A[1,2] = -im, -cis(-2t)
    A[2,1], A[2,2] = cis(2t), im
end
lh_exact = [cis(-1)*cos(1), cis(1)*sin(1)]
lh_errors = map((Magnus2(), Magnus4(), Magnus6(), CommutatorFree4())) do m
    y = ComplexF64[1, 0]
    lengths = lh_trace(y, lh_wave, m, norm)
    @assert maximum(abs, lengths .- 1) < 1e-14
    @printf("%s  wave error %.2e\n", m, norm(y - lh_exact))
    norm(y - lh_exact)
end
@assert lh_errors[3] < min(lh_errors[2], lh_errors[4])
@assert max(lh_errors[2], lh_errors[4]) < lh_errors[1]

# The first column grows as exp(800t). The other two are coupled.
lh_frame = StiefelProblem(; symplectic = true, track_R = true) do A, Q, t
    fill!(A, 0)
    A[1,1], A[4,4] = 800, -800
    A[2,5] = A[3,6] = A[5,3] = A[6,2] = 1
    A[5,2] = A[6,3] = -2
end
function lh_plane(method)
    Q, z = lh_eye(6, 3), zeros(3)
    d = lh_trace((Q,z), lh_frame, method, u -> symplectic_frame_error(u[1]))
    @assert orthogonality_error(Q) < 1e-14 && maximum(d) < 1e-14
    @assert abs(z[1] - 800) < 1e-11 && z[1] > log(floatmax(Float64))
    @printf("%s  peak defect %.2e  log growth %.0f\n",
            method, maximum(d), z[1])
    d
end
lh_st = lh_plane(StiefelRKMK4())
lh_sc = lh_plane(StiefelCayley())
##
# A forced wave with a cubic interaction and a nonlinear pendulum.
function lh_drive(γ)
    SemilinearProblem(DiagonalLinear(1im)) do r, u, t
        r[1] = cis(t) + γ * abs2(u[1]) * u[1]
    end
end
function lh_pendulum(ω)
    SemilinearProblem() do r, u, t
        r[1], r[2] = u[2], -ω^2 * sin(u[1])
    end
end
lh_pa = ParaExp(ClassicalRK4(); slices = 12, substeps = 16)
lh_pred = SDC(sweeps = 0)
@assert !has_error_estimate(lh_pred)
function lh_refusal(f, solver, reason)
    try
        f()
    catch e
        e isa ArgumentError || rethrow()
        @assert occursin(reason, sprint(showerror, e))
        @printf("%s %s.\n", solver, reason)
        return
    end
    error("Expected an ArgumentError")
end
lh_refusal(() -> paraexp!(ComplexF64[0], lh_drive(1), 1, lh_pa),
           "ParaExp", "requires a state-independent forcing g(t)")
lh_trial = TimeStepper(lh_pendulum(1), [0., 2.]; method = lh_pred)
lh_refusal(() -> adaptive_step!([0., 2.], lh_trial, 0.1; rtol = 1e-8),
           "SDC with zero sweeps", "gives no error estimate")
@assert last(lh_rk) > 1e5 * maximum(lh_exp)
@printf("Euclidean drift at t = 1 is %.2e\n", last(lh_rk))
##
# On the separatrix, q(t) = 2 atan(sinh(ωt)) and p(t) = q'(t).
lh_solution(x, ω) = [2atan(sinh(ω*x)), 2ω/cosh(ω*x)]
function lh_error(m, n)
    u = BigFloat[0, 2]
    s = TimeStepper(lh_pendulum(1), u; method = m)
    h = BigFloat(1)/n
    for j in 1:n
        step!(u, s, h)
    end
    norm(u - lh_solution(BigFloat(1), 1))
end
setprecision(256) do
    e = lh_error(TaylorMethod(order = 24), 256)
    m = SDC(nodes = :radau, num_nodes = 4, sweeps = 6)
    a, b = lh_error(m, 32), lh_error(m, 64)
    p = log2(a/b)
    @printf("Taylor error %.3e  SDC errors %.3e, %.3e  order %.3f\n",
            e, a, b, p)
    @assert e < BigFloat("1e-60") && abs(p - 7) < 0.1
end
function lh_correct(ω, parallel, h = 1/192)
    m = Parareal(ClassicalRK4(), ClassicalRK4(); slices = 12,
                 fine_step = h, tol = 1e-14, parallel)
    r = parareal!([0., 2.0ω], lh_pendulum(ω), 1, m)
    err = norm(r.state - lh_solution(1., ω))
    @printf("Frequency %d  h %.3g  iterations %d  change %.2e  error %.2e\n",
            ω, h, r.iterations, last(r.residuals), err)
    @assert r.converged && last(r.residuals) <= m.tol
    @assert r.iterations <= 6 && all(diff(r.residuals) .< 0)
    @assert last(r.residuals) < err < 1e-8
    r
end
lh_slow, lh_fast = lh_correct(1, false), lh_correct(3, false)
lh_linear = paraexp!(ComplexF64[0], lh_drive(0), 1, lh_pa)
lh_gap = abs(lh_linear.state[1] - cis(1))
@assert lh_gap < 1e-9
@printf("ParaExp wave error %.2e\n", lh_gap)
##
lh_threaded = lh_correct(3, true)
@assert isequal(lh_threaded.slab_states, lh_fast.slab_states)
@assert isequal(lh_threaded.residuals, lh_fast.residuals)
@printf("Threaded and serial corrections agree bit for bit.\n")
lh_finer = lh_correct(3, false, 1/384)
lh_gap3(r) = norm(r.state - lh_solution(1., 3))
lh_gain = lh_gap3(lh_fast)/lh_gap3(lh_finer)
@assert 15 < lh_gain < 17
@printf("Halving the fine step reduced the error by %.2f.\n", lh_gain)

lh_energy(Q) = dot(Q * lh_P, (Q * lh_P) ./ lh_I) / 2
lh_Q = lh_eye(3)
lh_E = lh_energy(lh_Q)
lh_mid = TimeStepper(StiefelProblem(lh_spin!; mode = :skew), lh_Q;
                     method = StiefelMidpoint())
for lh_j in 1:16
    step!(lh_Q, lh_mid, 1/16)
end
lh_dE = abs(lh_energy(lh_Q) - lh_E)
@assert lh_E ≈ 25/24 && norm(lh_Q - I) > 0.1
for lh_j in 1:16
    step!(lh_Q, lh_mid, -1/16)
end
lh_return = norm(lh_Q - I)
@assert lh_dE < 1e-14 && lh_return < 1e-14
@printf("Midpoint energy drift %.2e  return error %.2e\n", lh_dE, lh_return)
