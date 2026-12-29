# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module SymplecticTests

using Test, WaveTimeSteppers, DoubleFloats, FFTW, LinearAlgebra
import WaveTimeSteppers as W

velocity!(out, q, p, t) = copyto!(out, p)
force!(out, q, p, t) = (out .= .-q)
kick!(u, t, h) = (u[2] -= h*u[1])
drift!(u, t, h) = (u[1] += h*u[2])
const OSC = PartitionedProblem(velocity!, force!; energy = u -> (sum(abs2,u[1])+sum(abs2,u[2]))/2, model = :osc)
const FLOWS = SplitProblem(kick!, drift!; energy = u -> sum(abs2, u)/2, model = :osc)
const SPLITS = (SymplecticEuler(), SymplecticEuler(order = :pq),
                StormerVerlet(), StormerVerlet(variant = :position), Yoshida4(),
                Yoshida6(), Yoshida6(solution = :B), Yoshida6(solution = :C),
                BlanesMoan4(), BlanesMoan6())
const SPLIT_ORDERS = (1, 1, 2, 2, 4, 6, 6, 6, 4, 6)

function triple(base, T = Float64)
    w = 1/(2 - cbrt(T(2)))
    return SymmetricComposition(base, [w, 1-2w, w]; order = 4)
end

function integrate!(u, p, m, duration, n)
    s = TimeStepper(p, u; method = m)
    for _ in 1:n
        step!(u, s, duration/n)
    end
    return u
end
function oscillator_error(m, p, n)
    T = BigFloat
    initial = p isa SplitProblem ? T[1,0] : (q = T[1], p = T[0])
    u = integrate!(initial, p, m, one(T), n)
    q, v = p isa SplitProblem ? u : (u.q[1], u.p[1])
    return hypot(q - cos(one(T)), v + sin(one(T)))
end

# Generate both letters on a binary tree. Each exact subflow maps a prefix
# to all its extensions by repetitions of the same letter. The exact sum
# has coefficient 1/k! on *every* word of length k, including mixed words.
function letter!(u, h, bit)
    for j in (length(u) ÷ 2):-1:1
        term, i, k = u[j], 2j + bit, 1
        while i <= length(u)
            term *= h/k
            u[i] += term
            i, k = 2i + bit, k + 1
        end
    end
end
function word_errors(T, m, order)
    p = SplitProblem((u,t,h) -> letter!(u,h,0), (u,t,h) -> letter!(u,h,1))
    u = zeros(T, 2^(order+1)-1)
    u[1] = 1
    step!(u, TimeStepper(p, u; method = m), one(T))
    return [maximum(abs, u[2^k:2^(k+1)-1] .- one(T)/factorial(k)) for k in 1:order]
end

# The last two entries in each part solve the pendulum's variational
# equations with initial tangent columns (1,0) and (0,1). See Hairer,
# Lubich and Wanner (2006), Hairer2002, Lemma VI.4.1, pp. 191–192.
function pendulum_force!(f, q, p, t)
    f[1] = -sin(q[1])
    f[2] = -cos(q[1])*q[2]
    f[3] = -cos(q[1])*q[3]
end
function pendulum_map(m)
    u = ([0.8,1.0,0.0], [-0.3,0.0,1.0])
    initial = deepcopy(u)
    s = TimeStepper(PartitionedProblem(velocity!, pendulum_force!), u; method = m)
    step!(u, s, 0.125)
    J = [0.0 1.0; -1.0 0.0]
    D = [u[1][2] u[1][3]; u[2][2] u[2][3]]
    @test maximum(abs, transpose(D)*J*D - J) < 64eps()
    if !(m isa SymplecticEuler)
        step!(u, s, -0.125)
        @test maximum(maximum(abs, u[i] - initial[i]) for i in 1:2) < 128eps()
    end
end

function energy_history(m)
    # A thousand and twenty-four periods at 32 steps per period resolve
    # the stable oscillator and expose the accumulated damping of RK4.
    h, periods = 2π/32, 1024
    if m isa ClassicalRK4
        p = SemilinearProblem((r,u,t) -> (r[1] = u[2]; r[2] = -u[1]))
        u = [1.0, 0.0]
        energy = x -> sum(abs2,x)/2
    else
        p = OSC
        u = ([1.0], [0.0])
        energy = OSC.energy
    end
    s = TimeStepper(p, u; method = m)
    early = late = 0.0
    for i in 1:(periods*32)
        step!(u, s, h)
        drift = abs(energy(u) - 0.5)
        if i <= periods*16
            early = max(early, drift)
        else
            late = max(late, drift)
        end
    end
    return early, late, energy(u) - 0.5
end

# The stationary pulse follows from Zakharov and Shabat (1972), Zakharov1972,
# p. 62, equations (3) and (6), with κ = 2, η = 1/2 and time divided by two.
# The two exact flows are those of Blanes and Moan (2002), Blanes2002, p. 327.
function pulse_error(m, n)
    N, L = 256, 48.0
    x = (-N÷2:N÷2-1) .* (L/N)
    k = fftfreq(N, 2π*N/L)
    ψ = complex.(sech.(x))
    dispersion!(u,t,h) = (u .= ifft(fft(u) .* cis.((-h/2) .* k.^2)))
    phase!(u,t,h) = (u .*= cis.(h .* abs2.(u)))
    p = SplitProblem(dispersion!, phase!)
    u = integrate!(copy(ψ), p, m, 0.5, n)
    @test abs(sum(abs2, u) - sum(abs2, ψ)) < 5e-12
    return maximum(abs, u - cis(0.25)*ψ)
end

# The periodic wave has z = (u, u_t, u_x). With V′(u) = sin u this is
# Moore and Reich (2003), Moore2003a, p. 400, with their last field negated.
function wave!(g,z)
    g[1], g[2], g[3] = sin(z[1]), z[2], -z[3]
end
function linear_wave!(g,z)
    g[1], g[2], g[3] = z[1], z[2], -z[3]
end
function batch_wave!(g::AbstractMatrix, z::AbstractMatrix)
    @views begin
        g[1,:] .= sin.(z[1,:])
        g[2,:] .= z[2,:]
        g[3,:] .= .-z[3,:]
    end
end
function wave_problem(dx, grad = wave!)
    M = [0 -1 0; 1 0 0; 0 0 0]
    K = [0 0 1; 0 0 0; -1 0 0]
    return MultiSymplecticProblem(M, K, grad; dx, model = :wave)
end
function wave_data(T, n)
    dx = 2T(π)/n
    x = dx .* (0:n-1)
    k = 2tan(dx/2)/dx
    return [transpose(cos.(x)); transpose(sin.(x)./4); transpose(-k .* sin.(x))]
end

# The discrete spatial derivative on this Fourier mode is 2tan(dx/2)/dx
# by Frank, Moore and Reich (2006), Frank2006, preprint p. 6, (3.6).
# Match the other variable exactly to isolate each refinement.
function wave_error(n, steps, refine_time)
    dx, h = 2π/n, 1/steps
    z = wave_data(Float64, n)
    z[2,:] .= 0
    integrate!(z, wave_problem(dx, linear_wave!), PreissmannBox(), 1.0, steps)
    k = refine_time ? 2tan(dx/2)/dx : 1.0
    ω = hypot(1.0, k)
    angle = refine_time ? ω : 2atan(h*ω/2)/h
    return hypot(z[1,1] - cos(angle), z[2,1] + ω*sin(angle))
end

# The normalized Korteweg and de Vries (1895) equation (Korteweg1895,
# p. 423) uses ν = -1 and V = -u³/6 in Ascher and McLachlan (2004),
# Ascher2004, preprint pp. 1, 5, equations (1) and (7).
function kdv!(g,z)
    g[1], g[2], g[3], g[4] = 0, z[4]-z[2]^2/2, -z[3], z[2]
end
function kdv_problem(dx)
    M = [0 -0.5 0 0; 0.5 0 0 0; 0 0 0 0; 0 0 0 0]
    K = [0 0 0 -1; 0 0 1 0; 0 -1 0 0; 1 0 0 0]
    return MultiSymplecticProblem(M, K, kdv!; dx, model = :kdv)
end
function kdv_data(T, n, mode, phase)
    dx = 2T(π)/n
    x = mode .* dx .* (0:n-1) .+ phase
    k = 2tan(mode*dx/2)/dx
    return [transpose(sin.(x)./4); transpose(k .* cos.(x)./4);
            transpose(-k^2 .* sin.(x)./4); zeros(T,1,n)]
end

# Independent linearization using Kronecker products and analytic Hessians.
# The same factorization advances both tangent vectors. For KdV the mean of
# u vanishes and one redundant row fixes the additive potential freedom.
function box_check(T, kdv)
    n, h = 9, one(T)/16
    dx = 2T(π)/n
    if kdv
        p = kdv_problem(dx)
        Z = kdv_data(T, n, 1, zero(T))
        U = kdv_data(T, n, 1, one(T))
        V = kdv_data(T, n, 2, one(T)/3)
    else
        p = wave_problem(dx)
        Z = wave_data(T,n)
        U = circshift(Z, (0,1))
        V = circshift(Z, (0,3))
        V[2,:] .+= Z[1,:]
    end
    d = size(Z,1)
    Y = step!(copy(Z), TimeStepper(p, Z), h)
    P = circshift(Matrix{T}(I,n,n), (0,1))
    avg, diff = (P+I)/2, (P-I)/dx
    mid = (Y+Z)*transpose(avg)/2
    H, G = zeros(T,n*d,n*d), similar(Z)
    for j in 1:n
        block = ((j-1)*d+1):j*d
        p.gradS!(view(G,:,j), view(mid,:,j))
        H[block,block] = kdv ? T[0 0 0 0; 0 -mid[2,j] 0 1; 0 0 -1 0; 0 1 0 0] :
                                T[cos(mid[1,j]) 0 0; 0 1 0; 0 0 -1]
    end
    defect = p.M*(Y-Z)*transpose(avg)/h + p.K*(Y+Z)*transpose(diff)/2 - G
    @test maximum(abs, defect) < 512eps(T)
    time = kron(avg,T.(p.M))/h
    space = (kron(diff,T.(p.K)) - H*kron(avg,Matrix{T}(I,d,d)))/2
    lhs, rhs = time + space, (time - space)*[vec(U) vec(V)]
    A, b = copy(lhs), copy(rhs)
    if kdv
        row = (n-1)*d + 1
        A[row,:] .= 0
        A[row,end] = 1
        b[row,:] .= 0
        @test abs(sum(Y[2,:])) < 64eps(T)
    end
    next = A \ b
    @test maximum(abs, lhs*next - rhs) < 512eps(T)
    U1, V1 = reshape(next[:,1],d,n), reshape(next[:,2],d,n)
    R = multisymplectic_residual(p, Z, Y, U, U1, V, V1, h)
    @test eltype(R) == T && length(R) == n
    @test maximum(abs, R) < (T === BigFloat ? big"1e-60" : 1e-13)

    # Disturb the first node. Only the first and wrap-around cells can see
    # it. This also checks the orientation of the forms in (2.29) on p. 190
    # of Bridges and Reich (2001), Bridges2001.
    U1[1,1] += one(T)/8
    r = multisymplectic_residual(p, Z, Y, U, U1, V, V1, h)
    @test r[2:end-1] == R[2:end-1]
    @test min(abs(r[1]), abs(r[end])) > 1e-4
    ω(X,Y) = [dot(p.M*x,y) for (x,y) in zip(eachcol(X*transpose(avg)), eachcol(Y*transpose(avg)))]
    κ = [dot(p.K*x,y) for (x,y) in zip(eachcol((U+U1)/2), eachcol((V+V1)/2))]
    @test r ≈ (ω(U1,V1) - ω(U,V))/h + diff*κ atol = 256eps(T)
    return maximum(abs, R)
end

function check_restart(p, u, method)
    times = [0.0, 0.03, 0.14, 0.29, 0.35, 0.5]
    full = deepcopy(u)
    whole = evolve!(full, p, 0.5; method, step = 1/16, saveat = times)
    first = evolve!(u, p, 0.5; method, step = 1/16, saveat = times, stop_after = 3)
    @test first.restart isa EvolutionRestart
    @test first.time == 3/16
    sample = W.new_state(u)
    interpolate!(sample, first.stepper, 0.14)
    @test isequal(sample, whole.samples[3])
    last = evolve!(u, p, first.restart)
    @test isequal(u, full)
    @test isequal(vcat(first.samples, last.samples), whole.samples)
    @test vcat(first.sample_times, last.sample_times) == times
    @test whole.evaluations == first.evaluations + last.evaluations
    @test whole.accepted == first.accepted + last.accepted == 8
end

function varied_steps!(u, stepper, count)
    for i in 1:count
        step!(u, stepper, iseven(i) ? 1/100 : 1/128)
    end
    return nothing
end
function allocation_count(p, u, method)
    return allocation_count(TimeStepper(p, u; method), u)
end
function allocation_count(stepper::TimeStepper, u)
    varied_steps!(u, stepper, 4)
    return @allocated varied_steps!(u, stepper, 6)
end
function trial_allocations(s::TimeStepper, u)
    times = W.StepTimes(0.0, 0.125)
    W.trial!(s.trial,nothing,s.kernel,s.problem,u,times,0.125,true)
    return @allocated W.trial!(s.trial,nothing,s.kernel,s.problem,u,times,0.125,true)
end

function check_precision(T)
    for m in (Yoshida4(), Yoshida6(), BlanesMoan4(), BlanesMoan6(), GaussLegendreRK(3))
        u = (T[1], T[0])
        s = TimeStepper(OSC, u; method = m)
        @test s.last_step isa T
        step!(u, s, one(T)/8)
        step!(u, s, -one(T)/8)
        @test abs(u[1][1] - 1) + abs(u[2][1]) < 128eps(T)
    end
    for m in (Yoshida4(), Yoshida6(), BlanesMoan4(), BlanesMoan6())
        @test maximum(word_errors(T, m, method_order(m))) < 128eps(T)
    end
    for stages in 1:3
        m = GaussLegendreRK(stages)
        u = Complex{T}[1, im]
        p = SemilinearProblem((r,x,t) -> (r .= im .* abs2.(x) .* x), DiagonalLinear(-2im))
        step!(u, TimeStepper(p, u; method = m), one(T)/8)
        @test maximum(abs, abs2.(u) .- 1) < 64eps(T)
    end
    Z = wave_data(T, 7)
    s = TimeStepper(wave_problem(2T(π)/7), Z)
    Y = copy(Z)
    step!(Y, s, one(T)/8)
    step!(Y, s, -one(T)/8)
    @test maximum(abs, Y - Z) < 512eps(T)
end

# An independent simultaneous linear system for all stage values.
function coupled_reference(A, x, h, s)
    c, a, b = W.gauss_legendre_tableau(eltype(x), s)
    Y = (I - h*kron(a, A)) \ repeat(x,s)
    return x + h*A*reshape(Y,length(x),s)*b
end

@testset "Geometric time integration" begin

@testset "Order on independent grids and noncommuting flows" begin
    for (m, order) in zip(SPLITS, SPLIT_ORDERS)
        @test method_order(m) == order
        @test !has_error_estimate(m) && !W.needs_rotation(m)
        @test maximum(word_errors(BigFloat, m, order)) < 1e-65
        for p in (OSC, FLOWS)
            errors = [oscillator_error(m,p,n) for n in (8,16,32)]
            for i in 1:2
                @test abs(log2(errors[i]/errors[i+1]) - order) < 0.04
            end
        end
    end
    for m in (triple(StormerVerlet(), BigFloat), triple(GaussLegendreRK(1), BigFloat),
              GaussLegendreRK.(1:4)...)
        order = m isa GaussLegendreRK ? 2m.stages : 4
        @test method_order(m) == order
        @test !has_error_estimate(m) && !W.needs_rotation(m)
        errors = [oscillator_error(m, OSC, n) for n in (8,16,32)]
        for i in 1:2
            @test abs(log2(errors[i]/errors[i+1]) - order) < 0.04
        end
    end
    setprecision(BigFloat, 1680) do
        for m in (Yoshida4(), Yoshida6(), Yoshida6(solution = :B), Yoshida6(solution = :C),
                  BlanesMoan4(), BlanesMoan6())
            @test maximum(word_errors(BigFloat, m, method_order(m))) < BigFloat("1e-498")
        end
    end
end

@testset "Clocks, partitions and general symmetric compositions" begin
    p = PartitionedProblem((v,q,p,t) -> (v .= p .+ sin(t)), (f,q,p,t) -> (f .= cos(t) .- q))
    # The two rates have different times. The solution is (t sin t, t cos t).
    for m in (StormerVerlet(), StormerVerlet(variant = :position), Yoshida4(), Yoshida6(), BlanesMoan6())
        errors = map((8,16)) do n
            q, v = integrate!(([0.0],[0.0]), p, m, 1.0, n)
            hypot(q[1] - sin(1.0), v[1] - cos(1.0))
        end
        @test abs(log2(errors[1]/errors[2]) - method_order(m)) < 0.15
    end
    times = Tuple{Int,Float64,Float64}[]
    flow(i) = (u,t,h) -> push!(times,(i,t,h))
    p3 = SplitProblem(flow(1), flow(2), flow(3))
    r = evolve!([0.0], p3, (1.0,1.5); step = 0.5)
    @test times == [(1,1.0,0.25),(2,1.25,0.25),(3,1.25,0.5),(2,1.25,0.25),(1,1.25,0.25)]
    @test r.evaluations == 5
    @test r.stepper.method == StormerVerlet()
    empty!(times)
    evolve!([0.0], p3, (1.0,1.5); method = StormerVerlet(variant = :position), step = 0.5)
    @test first.(times) == [3,2,1,2,3]
    @test getindex.(times, 2) == [1.0,1.0,1.0,1.5,1.5]
    # The second and third forces sum to cos(t). Only the first flow advances time.
    forced = SplitProblem((u,t,h) -> nothing, (u,t,h) -> (u[1] += h*cos(t)/4),
                          (u,t,h) -> (u[1] += 3h*cos(t)/4))
    for m in (StormerVerlet(), Yoshida4(), Yoshida6(), BlanesMoan4(), BlanesMoan6())
        errors = [abs(integrate!(BigFloat[0],forced,m,one(BigFloat),n)[1] - sin(one(BigFloat))) for n in (4,8)]
        @test abs(log2(errors[1]/errors[2]) - method_order(m)) < 0.12
    end
    both = PartitionedProblem((v,q,p,t) -> (v.a .= p.a; v.b .= p.b),
                              (f,q,p,t) -> (f.a .= .-q.a; f.b .= .-q.b))
    for m in (StormerVerlet(), GaussLegendreRK())
        u = (q = (a = [1.0], b = [2.0]), p = (a = [0.0], b = [0.0]))
        @test components(u) == (u.q.a, u.q.b, u.p.a, u.p.b)
        evolve!(u, both, 0.25; method = m, step = 0.01)
        @test u.q.b[1] ≈ 2cos(0.25) atol = 1e-5
        @test u.p.a[1] ≈ -sin(0.25) atol = 1e-5
    end
    u = ([1.0], [0.0])
    run = evolve!(u, OSC, 0.125; step = 0.125)
    @test run.evaluations == 3 && W.problem_evaluations(OSC) == 0
    @test W.energy(OSC, u) == OSC.energy(u)
    @test_throws ArgumentError evolve!(u, PartitionedProblem(velocity!, force!; model = :other), run.restart)
    for (m, calls) in zip(SPLITS,(2,2,3,3,7,15,15,15,13,21))
        r = evolve!([1.0,0.0], FLOWS, 0.125; method = m, step = 0.125)
        @test r.evaluations == calls
    end
    half = SymmetricComposition(StormerVerlet(), [1//2,1//2]; order = 2)
    @test integrate!([1.0,0.0], FLOWS, half, 0.25, 1) ==
          integrate!([1.0,0.0], FLOWS, StormerVerlet(), 0.25, 2)
end

@testset "Symplectic tangent maps and signed steps" begin
    for m in (SPLITS..., triple(StormerVerlet()), triple(GaussLegendreRK(1)), GaussLegendreRK.(1:4)...)
        pendulum_map(m)
        u = [1.0, 0.3]
        if m isa SymplecticMethod && !(m isa GaussLegendreRK)
            s = TimeStepper(FLOWS, u; method = m)
            step!(u, s, 0.2)
            back = m isa SymplecticEuler ? SymplecticEuler(order = m.order === :qp ? :pq : :qp) : m
            step!(u, TimeStepper(FLOWS,u; method = back, start_time = 0.2), -0.2)
            @test u ≈ [1.0, 0.3] atol = 32eps()
        end
    end
end

@testset "Energy over 1024 periods and a Fourier solitary wave" begin
    verlet, yoshida, blanes, gauss, rk = energy_history.((StormerVerlet(), Yoshida4(), BlanesMoan4(),
                                                          GaussLegendreRK(2), ClassicalRK4()))
    @test 0.004 < verlet[2] < 0.005
    @test yoshida[2] < 0.00006
    @test blanes[2] < yoshida[2]/100
    for e in (verlet, yoshida, blanes)
        @test abs(e[1] - e[2]) < 1e-6*e[1]
    end
    @test max(gauss[1], gauss[2]) < 3e-11
    @test rk[3] < -0.01 && rk[2] > 1.9rk[1]
    for m in (StormerVerlet(), Yoshida4(), BlanesMoan4())
        @test abs(log2(pulse_error(m,8)/pulse_error(m,16)) - method_order(m)) < 0.12
    end
    @test pulse_error(BlanesMoan4(),16) < 4e-9
end

@testset "Gauss stages for linear, stiff and mixed systems" begin
    A = [-1000.0 3.0; 1.0 -700.0]
    x, h = [1.0,-0.25], 0.1
    noforce!(r,x,t) = fill!(r, 0)
    applied!(out,x) = mul!(out,A,x)
    shifted!(out,x,α) = copyto!(out, (I-α*A) \ x)
    for s in 1:4
        exact = coupled_reference(A,x,h,s)
        for L in (MatrixLinear(A), OperatorLinear(applied!,shifted!))
            p = SemilinearProblem(noforce!, L)
            @test integrate!(copy(x),p,GaussLegendreRK(s),h,1) ≈ exact atol = 1e-12 rtol = 0
        end
        pair = SemilinearProblem((r,x,t) -> foreach(f -> fill!(f, 0),r),
                                 PairLinear(A[1,1],A[1,2],A[2,1],A[2,2]))
        u = ([x[1]],[x[2]])
        integrate!(u, pair, GaussLegendreRK(s), h, 1)
        @test [u[1][1],u[2][1]] ≈ exact atol = 1e-12 rtol = 0
        diagonal = SemilinearProblem(noforce!,DiagonalLinear(diag(A)))
        @test integrate!(copy(x),diagonal,GaussLegendreRK(s),h,1) ≈
              coupled_reference(Diagonal(diag(A)),x,h,s) atol = 1e-12 rtol = 0
        for J in (A, (y,t) -> A, (J,y,t) -> copyto!(J,A))
            m = GaussLegendreRK(s; jacobian = J)
            @test integrate!(copy(x), SemilinearProblem(noforce!,MatrixLinear(A)), m, h, 1) ≈ exact atol = 1e-12 rtol = 0
        end
    end
    # The stiff linear part couples the stages but no distinct modes.
    # The workspace must stay independent of the number of wave numbers.
    stiff = GaussLegendreRK(3; solver = :fixedpoint)
    diagonal = SemilinearProblem(noforce!, DiagonalLinear(-1e6im))
    u = ones(ComplexF64, 1024)
    stepper = TimeStepper(diagonal,u; method = stiff)
    step!(u, stepper, 1/8)
    @test stepper.kernel.newton === nothing
    @test size(stepper.kernel.block.matrix) == (3,3)
    @test maximum(abs, abs2.(u) .- 1) < 32eps()
    @test allocation_count(diagonal,u,stiff) == 0
    pair = SemilinearProblem((r,x,t) -> foreach(f -> fill!(f, 0), r),
                             PairLinear(0, [1e4,1e5], [-1e4,-1e5], 0))
    pair_state = (ones(2), zeros(2), [2.0])
    paired_stepper = TimeStepper(pair,pair_state; method = stiff)
    step!(pair_state,paired_stepper,1/8)
    @test size(paired_stepper.kernel.block.matrix) == (6,6)
    @test maximum(abs, pair_state[1].^2 .+ pair_state[2].^2 .- 1) < 32eps()
    @test pair_state[3] == [2.0]
    @test allocation_count(pair,(ones(2),zeros(2)),stiff) == 0
    # For three fields Julia 1.10 can allocate in the common alias check
    # before the step. Measure the extra-field kernel separately.
    @test trial_allocations(paired_stepper,pair_state) == 0
    @test (@inferred TimeStepper(OSC, ([1.0],[0.0]); method = GaussLegendreRK())) isa TimeStepper
    # A nonseparable Hamiltonian H = q p grows in one coordinate while
    # contracting in the other. The quadratic first integral is their product.
    mixed = PartitionedProblem((r,q,p,t) -> copyto!(r,q), (r,q,p,t) -> (r .= .-p))
    for stages in 1:3
        u = ([0.8],[-0.4])
        step!(u,TimeStepper(mixed,u; method = GaussLegendreRK(stages)), 0.2)
        @test abs(u[1][1]*u[2][1] + 0.32) < 16eps()
        @test u[1][1] > 0.8 && u[2][1] > -0.4
    end
    # The cubic force depends on both real coordinates of a complex amplitude.
    cubic = SemilinearProblem((r,u,t) -> (r .= 5im .* abs2.(u) .* u))
    for stages in 1:3
        u = ComplexF64[1, 0.5im]
        integrate!(u, cubic, GaussLegendreRK(stages; solver = :newton), 0.1, 1)
        @test maximum(abs, abs2.(u) - [1.0,0.25]) < 64eps()
    end
    nonlinear = SemilinearProblem((r,u,t) -> (r .= -1000 .* u.^3))
    for solver in (:newton,:auto)
        y = only(integrate!([1.0], nonlinear, GaussLegendreRK(1; solver), 0.02, 1))
        @test abs(y - 1 + 20*((1+y)/2)^3) < 1e-13
    end
    timed = SemilinearProblem((r,x,t) -> (r[1] = t^7))
    @test only(integrate!([0.0],timed,GaussLegendreRK(4),1.0,1)) ≈ 1/8 atol = 16eps()
    @test only(integrate!([0.0],timed,triple(GaussLegendreRK(2)),1.0,16)) ≈ 1/8 atol = 1e-5
end

@testset "Box schemes on periodic grids" begin
    @test method_order(PreissmannBox()) == 2 && !has_error_estimate(PreissmannBox())
    for T in (Float64, BigFloat), kdv in (false,true)
        box_check(T,kdv)
    end
    for (coarse, fine) in ((9,17),(17,33),(33,65))
        ex = wave_error(coarse,8,false)/wave_error(fine,8,false)
        et = wave_error(9,coarse,true)/wave_error(9,fine,true)
        @test abs(log(ex)/log(fine/coarse) - 2) < 0.08
        @test abs(log(et)/log(fine/coarse) - 2) < 0.02
    end
    for n in (8,9)
        Z, dx = wave_data(Float64,n), 2π/n
        a = evolve!(copy(Z),wave_problem(dx),0.125; step = 0.125)
        b = evolve!(copy(Z),wave_problem(dx,batch_wave!),0.125; step = 0.125)
        @test a.evaluations == n*b.evaluations
        @test a.restart.state ≈ b.restart.state atol = 32eps()
        @test a.stepper.method isa PreissmannBox
    end
    # Both signs of the cubic term in Chen and Qin (2001), Chen2001, p. 194.
    for a in (-2,2)
        M = [0 1 0 0; -1 0 0 0; 0 0 0 0; 0 0 0 0]
        K = [0 0 -1 0; 0 0 0 -1; 1 0 0 0; 0 1 0 0]
        function gradient!(g,z)
            r = a*(z[1]^2 + z[2]^2)
            g[1], g[2], g[3], g[4] = r*z[1], r*z[2], z[3], z[4]
        end
        p = MultiSymplecticProblem(M, K, gradient!; dx = 0.2)
        Z = zeros(4, 5)
        Z[1,:] .= 1
        evolve!(Z,p,0.1; step = 0.01)
        @test maximum(abs, complex.(Z[1,:], Z[2,:]) .- cis(0.1a)) < 4e-5
        @test maximum(abs, Z[1,:].^2 .+ Z[2,:].^2 .- 1) < 64eps()
    end
end

@testset "Precision, restart, sampling and allocations" begin
    for T in (Float32,Float64,Double64,BigFloat)
        check_precision(T)
    end
    for m in (SPLITS..., triple(StormerVerlet()), GaussLegendreRK(2), GaussLegendreRK(2; solver = :newton))
        check_restart(OSC, (q = [1.0], p = [0.0]), m)
        @test allocation_count(OSC, ([1.0],[0.0]), m) == 0
    end
    for m in (StormerVerlet(), Yoshida4(), BlanesMoan6())
        check_restart(FLOWS, [1.0,0.0], m)
        @test allocation_count(FLOWS, [1.0,0.0], m) == 0
    end
    check_restart(wave_problem(2π/9), wave_data(Float64,9), PreissmannBox())
    check_restart(kdv_problem(2π/9), kdv_data(Float64,9,1,0.0), PreissmannBox())
    @test allocation_count(wave_problem(2π/9), wave_data(Float64,9), PreissmannBox()) == 0
    @test allocation_count(SemilinearProblem((r,u,t) -> fill!(r,0), DiagonalLinear(-im)),
                           ComplexF64[1], GaussLegendreRK(2)) == 0
end

@testset "Invalid inputs and transactional failures" begin
    @test_throws ArgumentError PartitionedProblem(velocity!, nothing)
    @test_throws ArgumentError SplitProblem(kick!)
    @test_throws ArgumentError SymplecticEuler(order = :pp)
    @test_throws ArgumentError StormerVerlet(variant = :unknown)
    @test_throws ArgumentError Yoshida6(solution = :D)
    @test_throws ArgumentError SymmetricComposition(StormerVerlet(), [0.1,0.9]; order = 2)
    @test_throws ArgumentError SymmetricComposition(StormerVerlet(), [0.1,0.1]; order = 2)
    @test_throws ArgumentError SymmetricComposition(StormerVerlet(), [1.0]; order = 3)
    @test_throws ArgumentError SymmetricComposition(SymplecticEuler(), [1.0]; order = 2)
    @test_throws ArgumentError GaussLegendreRK(0)
    @test_throws ArgumentError GaussLegendreRK(2; solver = :other)
    @test_throws ArgumentError GaussLegendreRK(2; solver = :fixedpoint, jacobian = ones(1,1))
    @test_throws ArgumentError GaussLegendreRK(1; tol = 0)
    @test_throws ArgumentError GaussLegendreRK(1; maxiter = 0)
    @test_throws ArgumentError TimeStepper(OSC, [1.0, 0.0])
    @test_throws ArgumentError TimeStepper(OSC, ([1.0],[0.0]); method = ClassicalRK4())
    @test_throws ArgumentError TimeStepper(wave_problem(0.1), zeros(3,7); method = LawsonRK4())
    @test_throws ArgumentError TimeStepper(FLOWS,[1.0,0.0]; method = GaussLegendreRK())
    @test_throws ArgumentError TimeStepper(OSC,([1.0],[0.0]); method = PreissmannBox())
    @test_throws ArgumentError TimeStepper(SemilinearProblem(copyto!),[1.0]; method = StormerVerlet())
    @test_throws ArgumentError evolve!([1.0,0.0],FLOWS,1.0; rtol = 1e-6)
    @test_throws ArgumentError Relaxation(Yoshida4())
    @test_throws ArgumentError Relaxation(PreissmannBox())
    @test_throws ArgumentError PreissmannBox(tol = NaN)
    @test_throws ArgumentError PreissmannBox(maxiter = -2)
    I2 = Matrix{Float64}(I,2,2)
    M = [0 -1; 1 0]
    @test_throws ArgumentError MultiSymplecticProblem(I2,M,copyto!; dx = 1)
    @test_throws ArgumentError MultiSymplecticProblem(M,I2,copyto!; dx = 1)
    @test_throws ArgumentError MultiSymplecticProblem(M,M,copyto!; dx = 0)
    @test_throws ArgumentError MultiSymplecticProblem(M,M,copyto!; dx = 1, bc = :wall)
    @test_throws DimensionMismatch MultiSymplecticProblem(M,zeros(3,3),copyto!; dx = 1)
    p, Z = wave_problem(0.5), zeros(3,7)
    @test_throws DimensionMismatch TimeStepper(p,zeros(2,7))
    @test_throws ArgumentError TimeStepper(p,zeros(ComplexF64,3,7))
    @test_throws ArgumentError multisymplectic_residual(p,Z,Z,Z,Z,Z,Z,0)
    @test_throws DimensionMismatch multisymplectic_residual(p,Z,Z,Z,Z,Z,Z[:,1:6],0.1)
    @test_throws ArgumentError step!(Z, TimeStepper(wave_problem(0.5,(g,z) -> (g[1] = 0)),Z),0.1)
    for (problem,state,m) in ((OSC, ([1.0],[0.0]), GaussLegendreRK(2; maxiter = 1, solver = :fixedpoint)),
                              (p, wave_data(Float64,7), PreissmannBox(maxiter = 1)))
        s = TimeStepper(problem,state; method = m)
        before = deepcopy(state)
        @test_throws DomainError step!(state,s,0.75)
        @test state == before && current_time(s) == 0
    end
    inconsistent = zeros(4,7)
    inconsistent[2,:] .= 1.0
    @test_throws DomainError step!(inconsistent,TimeStepper(kdv_problem(0.5),inconsistent),0.125)
end

end # testset
end # module
