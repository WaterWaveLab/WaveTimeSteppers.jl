# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, Printf
using LinearAlgebra: I

# Hairer, Lubich and Wanner (2006), Section I.2.11, start at periapsis.
gm_e = 0.6
gm_start = ([1 - gm_e, 0.0], [0.0, sqrt((1 + gm_e)/(1 - gm_e))])
gm_H(q, p) = sum(abs2, p)/2 - 1/sqrt(sum(abs2, q))
gm_L(q, p) = q[1]*p[2] - q[2]*p[1]
@assert gm_H(gm_start...) == -0.5 && gm_L(gm_start...) == 0.8

# The mixed branch is the deliberately nonseparable example in Step 2.
function gm_problem(method; mixed = false)
    function dq!(v, q, p, t)
        copyto!(v, p)
        mixed && (v[2] += q[1]/2)
    end
    function dp!(f, q, p, t)
        if mixed
            f[1], f[2] = -q[1] - p[2]/2 - q[1]^3, -q[2]
        else
            f .= .-q ./ sqrt(sum(abs2, q))^3
        end
    end
    if method isa ClassicalRK4
        return SemilinearProblem() do r, u, t
            dq!(r[1], u[1], u[2], t)
            dp!(r[2], u[1], u[2], t)
        end
    end
    return PartitionedProblem(dq!, dp!)
end

function gm_orbit(method, initial, steps = 64)
    q, p = u = map(copy, initial)
    H0, L0 = gm_H(q, p), gm_L(q, p)
    prob = gm_problem(method)
    s = TimeStepper(prob, u; method)
    peaks = zeros(100)
    drift, late_min = 0.0, Inf
    for k in eachindex(peaks), j in 1:steps
        step!(u, s, 2π/steps)
        err = abs((gm_H(q, p) - H0)/H0)
        peaks[k] = max(peaks[k], err)
        k > 50 && (late_min = min(late_min, err))
        drift = max(drift, abs(gm_L(q, p) - L0))
    end
    name = nameof(typeof(method))
    label = method isa GaussLegendreRK ? string(method) : name
    @printf("%-18s  peak |dH/H| = %.3e   max |dL| = %.2e\n",
            label, maximum(peaks), drift)
    return (; peaks, drift, late_min, change = (gm_H(q, p) - H0)/abs(H0))
end
gm_splits = (StormerVerlet(), Yoshida4(), BlanesMoan6())
gm_orbits = map(m -> gm_orbit(m, gm_start), gm_splits)
gm_peaks = map(r -> maximum(r.peaks), gm_orbits)
@assert 0.08 > gm_peaks[1] > gm_peaks[2] > gm_peaks[3] > 0
for gm_run in gm_orbits
    @assert gm_run.drift < 1e-12
    @assert gm_run.late_min < 0.1 * gm_run.peaks[1]
    @assert maximum(gm_run.peaks) < 1.1 * gm_run.peaks[1]
end
##
gm_rk = gm_orbit(ClassicalRK4(), gm_start)
gm_g2 = gm_orbit(GaussLegendreRK(2), gm_start)
gm_g3 = gm_orbit(GaussLegendreRK(3), gm_start)
@assert gm_rk.peaks[1] < gm_peaks[1] < -gm_rk.change
@assert minimum(diff(gm_rk.peaks)) > 0
@assert maximum(gm_g3.peaks) < maximum(gm_g2.peaks) < 2e-4
@assert max(gm_g2.drift, gm_g3.drift) < 1e-12
@printf("RK4 first peak = %.3e   final dH/|H0| = %.4e\n",
        gm_rk.peaks[1], gm_rk.change)

# Deliberately apply separable updates to a mixed Hamiltonian.
function gm_defect(method)
    prob = gm_problem(method; mixed = true)
    function advance(x)
        u = (x[1:2], x[3:4])
        step!(u, TimeStepper(prob, u; method), 0.25)
        return vcat(u...)
    end
    x = [0.7, 0.3, 0.2, -0.4]
    J = [0.0 0 1 0; 0 0 0 1; -1 0 0 0; 0 -1 0 0]
    δ = 1e-5
    D = zeros(4, 4)
    for k in 1:4
        d = zeros(4)
        d[k] = δ
        D[:, k] = (advance(x + d) - advance(x - d))/(2δ)
    end
    return maximum(abs, D' * J * D - J)
end
gm_defects = map(gm_defect, (gm_splits..., ClassicalRK4(),
                             GaussLegendreRK(2), GaussLegendreRK(3)))
@assert minimum(gm_defects[1:3]) > 0.01
@assert gm_defects[4] > 1e-5 && maximum(gm_defects[5:6]) < 1e-9
@printf("Mixed defects for Verlet, Y4 and BM6 = %.2e  %.2e  %.2e\n",
        gm_defects[1:3]...)
@printf("Mixed defects for RK4, G2 and G3     = %.2e  %.2e  %.2e\n",
        gm_defects[4:6]...)
##
# The same density F(x) = a (x² - b)²/4 covers all three energy problems.
function gm_wells(G, L, a, b; dissipative = false)
    F(u) = @. (a/4)*(u^2 - b)^2
    dF(u) = @. a*u*(u^2 - b)
    grad!(g, u) = (@. g = a*u*(u^2 - b))
    EnergyProblem(MatrixLinear(G), MatrixLinear(L), u -> sum(F(u)), grad!;
                  potential_density = F, potential_derivative = dF,
                  dissipative)
end

function gm_trace(prob, u0, method, h, n)
    u = copy(u0)
    s = TimeStepper(prob, u; method)
    E = [WaveTimeSteppers.energy(prob, u)]
    Q = method isa AverageVectorField ? nothing : [modified_energy(s)]
    for k in 1:n
        step!(u, s, h)
        push!(E, WaveTimeSteppers.energy(prob, u))
        isnothing(Q) || push!(Q, modified_energy(s))
    end
    return (; E, Q, u, s)
end

gm_I = Matrix{Float64}(I, 16, 16)
gm_Lac = 4*(2gm_I - circshift(gm_I, (1,0)) - circshift(gm_I, (-1,0)))
gm_ac = gm_wells(-gm_I, gm_Lac, 1.0, 1.0; dissipative = true)
gm_field = [0.15 + 0.2*cospi(j/8) + 0.2*(-1)^j for j in 0:15]
gm_h = 0.4
gm_explicit = SemilinearProblem((v,u,t) -> (v .= u - gm_Lac*u - u.^3))
gm_bad = copy(gm_field)
gm_step = TimeStepper(gm_explicit, gm_bad; method = ClassicalRK4())
step!(gm_bad, gm_step, gm_h)
gm_first = maximum(abs, gm_bad)
step!(gm_bad, gm_step, gm_h)
@assert gm_first > 90 && maximum(abs, gm_bad) > 1e20
gm_methods = (SAVCN(), RelaxedSAV(), IEQCN(), AverageVectorField())
gm_flow = map(m -> gm_trace(gm_ac, gm_field, m, gm_h, 20), gm_methods)
for gm_run in gm_flow
    @assert maximum(diff(gm_run.E)) < 0
    @assert isnothing(gm_run.Q) || maximum(diff(gm_run.Q)) < 0
end
@printf("Allen-Cahn at h = %.1f   RK4 max |u| = %.2f then %.3e\n",
        gm_h, gm_first, maximum(abs, gm_bad))

gm_J = [0.0 1.0; -1.0 0.0]
gm_unit = gm_wells(gm_J, gm_I[1:2, 1:2], 0.0, 0.0)
gm_two(m) = gm_trace(gm_unit, [1.0, 0.0], m, 1.0, 2)
gm_bdf = gm_two(SAVBDF2())
@assert abs(gm_bdf.E[3]/gm_bdf.E[1] - 61/65) < 1e-14
@assert abs(gm_bdf.Q[2] - 9/10) < 1e-14
@assert abs(gm_bdf.Q[3] - 99/130) < 1e-14
gm_loss = sum(abs2, gm_bdf.u - 2*[0.6, -0.8] + [1.0, 0.0])/4
@assert gm_bdf.Q[2] - gm_bdf.Q[3] ≈ gm_loss && gm_loss ≈ 9/65
for gm_m in (SAVCN(), AverageVectorField())
    @assert maximum(abs, gm_two(gm_m).E .- 0.5) < 1e-14
end
@printf("BDF2 E2/E0 = %.8f   two-level Q1 = %.6f   Q2 = %.6f\n",
        gm_bdf.E[3]/gm_bdf.E[1], gm_bdf.Q[2], gm_bdf.Q[3])
##
# Linearise sin(u) at the mean of the four corners of each cell.
function gm_box(Z, dx, h, c = Float64[])
    M = [0 -1 0; 1 0 0; 0 0 0]
    K = [0 0 1; 0 0 0; -1 0 0]
    function grad!(g, z)
        for j in axes(z, 2)
            g[1,j] = isempty(c) ? sin(z[1,j]) : c[j]*z[1,j]
            g[2,j], g[3,j] = z[2,j], -z[3,j]
        end
    end
    prob = MultiSymplecticProblem(M, K, grad!; dx, vectorized = true)
    s = TimeStepper(prob, Z; method = PreissmannBox())
    return step!(copy(Z), s, h), prob
end

gm_dx, gm_dt = 2π/9, 0.1
gm_x = gm_dx .* (0:8)
gm_Z = zeros(3, 9)
gm_Z[1,:] = 0.4 .* cos.(gm_x)
gm_Z[3,:] = -0.4 * (2tan(gm_dx/2)/gm_dx) .* sin.(gm_x)
gm_Z1, gm_wave = gm_box(gm_Z, gm_dx, gm_dt)
gm_mid = (gm_Z[1,:] + gm_Z1[1,:])/2
gm_c = cos.((gm_mid + circshift(gm_mid, -1))/2)
gm_U, gm_V = zeros(3, 9), zeros(3, 9)
gm_U[1,:] .= 1
gm_V[2,:] = cos.(gm_x)
gm_U1, _ = gm_box(gm_U, gm_dx, gm_dt, gm_c)
gm_V1, _ = gm_box(gm_V, gm_dx, gm_dt, gm_c)
gm_res = multisymplectic_residual(gm_wave, gm_Z, gm_Z1, gm_U, gm_U1,
                                  gm_V, gm_V1, gm_dt)
@assert maximum(abs, gm_V1[3,:]) > 0.05
@assert maximum(abs, gm_res) < 1e-13
@printf("Sine-Gordon maximum cell defect = %.2e\n", maximum(abs, gm_res))

gm_gap(r) = maximum(abs, r.Q - r.E)
gm_limit = 1e-13
@assert gm_gap(gm_flow[1]) > 1 && gm_gap(gm_flow[2]) < gm_limit
@printf("Allen-Cahn max |Q-E|   SAV = %.3e   relaxed < %.0e\n",
        gm_gap(gm_flow[1]), gm_limit)
gm_quartic = gm_wells(gm_J, gm_I[1:2, 1:2], 1.0, 0.0)
gm_nl = map(m -> gm_trace(gm_quartic, [1.0, 0.0], m, 0.1, 100),
            (SAVCN(), RelaxedSAV(), AverageVectorField()))
for gm_run in gm_nl[1:2]
    @assert maximum(abs, gm_run.Q .- 0.75) < 1e-13
    @assert gm_gap(gm_run) > 0.01
end
gm_err = maximum(abs, gm_nl[3].E .- 0.75)
@assert gm_err < 1e-13
@printf("Quartic max |Q-E|   SAV = %.3e   relaxed = %.3e\n",
        gm_gap(gm_nl[1]), gm_gap(gm_nl[2]))
@printf("Quartic max |E-E0|  AVF = %.2e\n", gm_err)
##
gm_kick!(u, t, h) = (u[2] -= h*u[1])
gm_drift!(u, t, h) = (u[1] += h*u[2])
gm_split = SplitProblem(gm_kick!, gm_drift!)
gm_w = 1/(2 - cbrt(2.0))
gm_comp = SymmetricComposition(StormerVerlet(), [gm_w, 1-2gm_w, gm_w];
                              order = 4)
gm_u = [1.0, 0.0]
gm_s = TimeStepper(gm_split, gm_u; method = gm_comp)
step!(gm_u, gm_s, 0.25)
gm_y = [1.0, 0.0]
step!(gm_y, TimeStepper(gm_split, gm_y; method = Yoshida4()), 0.25)
@assert maximum(abs, gm_y - gm_u) < 1e-14
step!(gm_u, gm_s, -0.25)
@assert maximum(abs, gm_u - [1.0, 0.0]) < 1e-14

gm_single = modified_energy(gm_bdf.s; history = false)
@assert gm_single ≈ WaveTimeSteppers.energy(gm_unit, gm_bdf.u)
@assert gm_single ≈ 61/130 && gm_single < modified_energy(gm_bdf.s)
gm_coarse = gm_trace(gm_ac, gm_field, RelaxedSAV(), 0.6, 20)
@assert maximum(diff(gm_coarse.Q)) < 1e-13
@assert maximum(diff(gm_coarse.E)) > 0.01
@printf("Composition return error = %.2e   single Q2 = %.6f\n",
        maximum(abs, gm_u - [1.0, 0.0]), gm_single)
@printf("Relaxed SAV at h = 0.6   largest rise in E = %.3e\n",
        maximum(diff(gm_coarse.E)))
