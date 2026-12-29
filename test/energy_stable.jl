# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module EnergyStableTests

using Test, LinearAlgebra, DoubleFloats, WaveTimeSteppers
const W = WaveTimeSteppers
const methods_to_test = (SAVCN(), SAVBDF2(), RelaxedSAV(), RelaxedSAV(base = :bdf2),
                         IEQCN(), IEQBDF2(), AverageVectorField())
twostep(m) = m isa Union{SAVBDF2,IEQBDF2} || (m isa RelaxedSAV && m.base == :bdf2)
scalar(m) = m isa Union{SAVCN,SAVBDF2,RelaxedSAV}

# The four spatial examples use the energies of Celledoni et al. (2012),
# examples 2, 3, 8 and 9, with periodic differences, a defocusing cubic
# nonlinearity and a real inner product on complex states.
function example(name)
    dissipative = name in (:allen_cahn, :cahn_hilliard)
    if name in (:duffing, :pendulum)
        u = [0.8, -0.3]
        G = [0.0 1.0; -1.0 0.0]
        L = [Float64(name == :duffing) 0.0; 0.0 1.0]
        dx = 1.0
    else
        n = 8
        dx = dissipative ? 0.4 : 0.8
        x = (2π/n) .* (0:n-1)
        shift = circshift(Matrix{Float64}(I, n, n), (0, 1))
        lap = (shift + transpose(shift) - 2I) / dx^2
        L = -(dissipative ? 0.25 : 1.0) .* lap
        if name == :nls
            G = -im .* Matrix{Float64}(I, n, n)
            u = @. (0.5 + 0.1cos(2x)) * cis(x)
        elseif name == :kdv
            G = (shift - transpose(shift)) / (2dx)
            u = @. 0.2 + 0.15cos(x) + 0.05sin(2x)
        else
            G = name == :allen_cahn ? -Matrix{Float64}(I, n, n) : lap
            u = @. 0.3 + 0.18cos(x) + 0.08sin(2x) + 0.025cos(4x)
        end
    end
    function density(v)
        name == :duffing && return [v[1]^4 / 4, 0.0]
        name == :pendulum && return [1 - cos(v[1]), 0.0]
        name == :nls && return abs2.(v).^2 ./ 4
        name == :kdv && return .-v.^3
        return (v.^2 .- 1).^2 ./ 4
    end
    function derivative(v)
        name == :duffing && return [v[1]^3, 0.0]
        name == :pendulum && return [sin(v[1]), 0.0]
        name == :nls && return abs2.(v) .* v
        name == :kdv && return -3 .* v.^2
        return v.^3 .- v
    end
    p = EnergyProblem(MatrixLinear(G), MatrixLinear(L), v -> dx * sum(density(v)),
                      (g,v) -> copyto!(g, derivative(v)); potential_density = density,
                      potential_derivative = derivative, inner = (a,b) -> dx * real(dot(a,b)),
                      quad_weight = dx, dissipative, model = name)
    # The reference solves the original unsplit system without auxiliary variables.
    ode = SemilinearProblem((du,v,t) -> mul!(du, G, L*v + derivative(v)))
    return p, u, ode
end

function endpoint(p, u, m, duration, n)
    v = copy(u)
    evolve!(v, p, duration; method = m, step = duration/n)
    return v
end

const scenarios = (:duffing, :pendulum, :nls, :kdv, :allen_cahn, :cahn_hilliard)
function convergence(name)
    p, u, ode = example(name)
    duration = name == :cahn_hilliard ? 1/16 : 1/2
    ref = endpoint(ode, u, ClassicalRK4(), duration, 2048)
    check = endpoint(ode, u, ClassicalRK4(), duration, 1024)
    for m in methods_to_test
        @testset "$m" begin
            errors = [norm(endpoint(p, u, m, duration, n) - ref) for n in (32, 64, 128)]
            @test norm(check - ref) < minimum(errors) / 1000
            orders = log2.(errors[1:2] ./ errors[2:3])
            @test all(q -> 1.85 < q < 2.15, orders)
        end
    end
end
@testset "second order on a fixed grid for $name" for name in scenarios
    convergence(name)
end

function balances(name)
    p, u0, _ = example(name)
    h = p.dissipative ? 1.0 : 1/32
    for m in methods_to_test
        @testset "$m" begin
            u = copy(u0)
            s = TimeStepper(p, u; method = m)
            avf = m isa AverageVectorField
            initial = W.energy(p, u)
            e = avf ? initial : modified_energy(s)
            @test abs(e - initial) < 5e-15
            for n in 1:24
                step!(u, s, h)
                next = avf ? W.energy(p, u) : modified_energy(s)
                if twostep(m) && n == 1
                    # The first pair defines the reference for the BDF2 inequality.
                    start = modified_energy(s; history = false)
                    @test p.dissipative ? start <= initial + 1e-13 : abs(start - initial) < 1e-13
                elseif p.dissipative || twostep(m)
                    @test next <= e + 1e-13
                else
                    @test abs(next - initial) < (avf ? 1e-14 : 1e-13)
                end
                name == :cahn_hilliard && @test abs(sum(u) - sum(u0)) < 1e-12
                e = next
            end
            if avf && !p.dissipative
                for _ in 1:24
                    step!(u, s, -h)
                end
                @test norm(u - u0) < 3e-14
            end
        end
    end
end
@testset "energy balance for $name" for name in scenarios
    balances(name)
end


# Compare the elimination with a solve in the enlarged space (u, r) or (u, q).
# The reference assembles the whole block generator and never uses a shifted solve.
function enlarged(m)
    G = [0.0 1 -2; -1 0 0.5; 2 -0.5 0]
    L = [2.0 1 0; 1 3 -1; 0 -1 2]
    F(x) = x.^4 ./ 4
    g(x) = x.^3
    p = EnergyProblem(MatrixLinear(G), MatrixLinear(L), x -> sum(F(x)),
                      (y,x) -> (y .= x.^3); potential_density = F, potential_derivative = g)
    c = m.C0
    u = [0.75, -0.5, 0.25]
    s = TimeStepper(p, u; method = m)
    root(x) = sqrt.((scalar(m) ? [sum(F(x))] : F(x)) .+ c)
    y = vcat(u, root(u))
    old = copy(y)
    h = 0.2
    for n in 1:6
        bdf = twostep(m) && n > 1
        θ, τ = bdf ? (1.0, 2h/3) : (0.5, h)
        x = y[1:3]
        pred = n == 1 ? x + (h/2)*G*(L*x + g(x)) : x + θ*(x - old[1:3])
        b = g(pred) ./ root(pred)
        B = scalar(m) ? reshape(b, :, 1) : Matrix(Diagonal(b))
        K = [G*L G*B; transpose(B)*G*L/2 transpose(B)*G*B/2]
        origin = bdf ? (4y - old)/3 : y
        next = (I - τ*θ*K) \ ((I + τ*(1-θ)*K)*origin)
        before = modified_energy(s)
        step!(u, s, h)
        actual = scalar(m) ? [sav_variable(s)] : only(s.kernel.current)
        @test norm(vcat(u, actual) - next) < 1e-14
        if bdf
            d = next - 2y + old
            loss = dot(d[1:3], L*d[1:3])/4 + sum(abs2, d[4:end])/2
            @test abs(before - modified_energy(s) - loss) < 1e-14
        end
        old, y = y, next
    end
end

@testset "independent coupled systems and second-difference loss" begin
    for m in (SAVCN(C0 = 2), SAVBDF2(C0 = 2), IEQCN(C0 = 2), IEQBDF2(C0 = 2))
        enlarged(m)
    end

    # A unit oscillator gives a rational counterexample to exact conservation
    # by BDF2. The CN start has amplitude (3 − 4i)/5, followed by (−11 − 62i)/65.
    p = EnergyProblem(DiagonalLinear(-im), DiagonalLinear(1), u -> 0.0, (g,u) -> fill!(g, 0);
                      potential_density = u -> zero(real(u)), potential_derivative = zero)
    for m in (SAVBDF2(), IEQBDF2(), RelaxedSAV(base = :bdf2))
        u = ComplexF64[1]
        s = TimeStepper(p, u; method = m)
        step!(u, s, 1)
        @test u[1] ≈ (3 - 4im)/5
        @test modified_energy(s) ≈ 9/10
        step!(u, s, 1)
        @test u[1] ≈ (-11 - 62im)/65
        @test 2modified_energy(s; history = false) ≈ 61/65
        @test modified_energy(s) < 9/10
    end
end

@testset "history, samples, restarts and changed data" begin
    p, u0, _ = example(:nls)
    bits(x) = reinterpret(UInt64, x)
    for m in methods_to_test
        u, v = copy(u0), copy(u0)
        saveat = [0.0, 0.003, 0.038, 0.12, 0.13, 0.2, 0.225, 0.5]
        whole = evolve!(u, p, 0.5; method = m, step = 1/32, saveat)
        paused = evolve!(v, p, 0.5; method = m, step = 1/32, saveat, stop_after = 4)
        resumed = evolve!(v, p, paused.restart)
        @test bits(v) == bits(u)
        @test vcat(paused.samples, resumed.samples) == whole.samples
        @test vcat(paused.sample_times, resumed.sample_times) == saveat
        @test whole.evaluations > 0
        @test whole.accepted == paused.accepted + resumed.accepted
        @test whole.restart.model == :nls
        @test bits(endpoint(p, u0, m, 0.5, 16)) == bits(u)
        if !(m isa AverageVectorField)
            @test modified_energy(whole.stepper) == modified_energy(resumed.stepper)
        end
        s = whole.stepper
        mid = interpolate!(similar(u), s, 0.49)
        @test mid == interpolate!(similar(u), s, 0.49)
        @test interpolate!(similar(u), s, 0.5) == u
        step!(u, s, 1/32)
        step!(v, resumed.stepper, 1/32)
        @test bits(v) == bits(u)
        # A changed state must discard both levels. The new trial agrees with a new run.
        u .*= 0.8
        fresh = copy(u)
        step!(fresh, TimeStepper(p, fresh; method = m), 1/32)
        step!(u, s, 1/32)
        @test bits(u) == bits(fresh)
        @test method_order(m) == 2
        @test !has_error_estimate(m)
        @test_throws ArgumentError adaptive_step!(u, s, 1/32)
        @test_throws ArgumentError Relaxation(m)
    end
end

function rotation()
    F(x) = abs2.(x).^2 ./ 4
    dF(x) = abs2.(x) .* x
    return EnergyProblem(DiagonalLinear(-im), DiagonalLinear(1), x -> sum(F(x)),
                         (y,x) -> (y .= abs2.(x) .* x); potential_density = F,
                         potential_derivative = dF)
end

function check_precision(T)
    p = rotation()
    for m in methods_to_test
        u = Complex{T}[1, T(1)/2]
        s = TimeStepper(p, u; method = m)
        E = W.energy(p, u)
        @test E isa T
        for n in 1:16
            step!(u, s, T(1)/64)
        end
        exact = Complex{T}[cis(-T(1)/2), cis(-T(5)/16)/2]
        @test norm(u - exact) < T(1)/1000
        @test eltype(u) == Complex{T}
        measured = m isa AverageVectorField ? W.energy(p, u) : modified_energy(s)
        @test measured isa T
        if !twostep(m)
            @test abs(measured - E) < 128eps(T)
        end
        scalar(m) && @test sav_variable(s) isa T
    end
end
@testset "real calculus for complex waves in $T" for T in (Float32, Float64, Double64, BigFloat)
    check_precision(T)
end

@testset "coupled solves in the precision of the state" begin
    F(x) = x.^4 ./ 4
    p = EnergyProblem(MatrixLinear([0 1; -1 0]), MatrixLinear([2 1; 1 3]),
                      x -> sum(F(x)), (g,x) -> (g .= x.^3);
                      potential_density = F, potential_derivative = x -> x.^3)
    for T in (Float32, Float64, Double64, BigFloat), m in (SAVCN(), IEQCN(), AverageVectorField())
        u = T[1, T(1)/3]
        s = TimeStepper(p, u; method = m)
        e = W.energy(p, u)
        for n in 1:5
            step!(u, s, one(T)/4)
        end
        final = m isa AverageVectorField ? W.energy(p, u) : modified_energy(s)
        @test abs(final - e) < 200eps(T)
    end
end

# Measure the cost of the extra calls after compilation. The pointwise
# callbacks also reuse storage so that only the stepper is under test.
function allocated_steps(u, s, vary)
    function batch(n)
        for j in 1:n
            step!(u, s, vary && iseven(j) ? 0.009 : 0.01)
        end
    end
    batch(4)
    return (@allocated batch(8)) - (@allocated batch(4))
end

function check_storage(m)
    u = [0.5, -0.2]
    f, d = similar(u), similar(u)
    p = EnergyProblem(DiagonalLinear(-1), DiagonalLinear(2), x -> sum(t -> t^4, x)/4,
                      (g,x) -> (g .= x.^3); potential_density = x -> (f .= x.^4 ./ 4),
                      potential_derivative = x -> (d .= x.^3), dissipative = true)
    s = TimeStepper(p, u; method = m)
    @test allocated_steps(u, s, false) == 0
    @test allocated_steps(u, s, true) == 0
end

@testset "reuse of diagonal work arrays for $m" for m in methods_to_test
    check_storage(m)
end

@testset "original energy and reversal at high precision" begin
    setprecision(BigFloat, 256) do
        for pendulum in (false, true)
            E(u) = u[2]^2/2 + (pendulum ? 1 - cos(u[1]) : u[1]^2/2 + u[1]^4/4)
            function grad!(g, u)
                g[1] = pendulum ? sin(u[1]) : u[1] + u[1]^3
                g[2] = u[2]
            end
            p = EnergyProblem(MatrixLinear([0 1; -1 0]), grad!; energy = E)
            u = BigFloat[1, 0]
            s = TimeStepper(p, u; method = AverageVectorField(quad_order = 12))
            E0 = E(u)
            for h in (big"0.015625", -big"0.015625"), n in 1:16
                step!(u, s, h)
                @test abs(E(u) - E0) < big"1e-60"
            end
            @test norm(u - [1,0]) < big"1e-60"
        end
    end
end

@testset "relaxation stops at the energy boundary" begin
    F(x) = sum(t -> (t^2 - 1)^2 / 4, x)
    p = EnergyProblem(DiagonalLinear(-1), DiagonalLinear(0.7), F,
                      (g,x) -> (g .= x.^3 .- x); dissipative = true)
    for (base, h, count) in ((:cn, 5.0, 1), (:bdf2, 1.0, 2))
        u = [1.5]
        s = TimeStepper(p, u; method = RelaxedSAV(; base))
        if count == 2
            step!(u, s, h)
            @test sav_variable(s) == sqrt(1 + F(u))
        end
        before = modified_energy(s)
        r = sav_variable(s)
        step!(u, s, h)
        # The target lies strictly beyond the upper root of the admissible
        # quadratic. Every further move towards it would increase the energy.
        centre = base == :cn ? 0.0 : 2r/5
        @test centre < sav_variable(s) < sqrt(1 + F(u))
        @test abs(modified_energy(s) - before) < 1e-14
    end
end

@testset "a new step length uses one midpoint step with the accepted auxiliary value" begin
    p, u0, _ = example(:duffing)
    for (m, cn) in ((SAVBDF2(), SAVCN()), (IEQBDF2(), IEQCN()))
        u, v = copy(u0), copy(u0)
        s, t = TimeStepper(p, u; method = m), TimeStepper(p, v; method = cn)
        step!(u, s, 0.25)
        step!(v, t, 0.25)
        before = modified_energy(s; history = false)
        step!(u, s, 0.125)
        step!(v, t, 0.125)
        @test u == v
        @test abs(modified_energy(s; history = false) - before) < 1e-14
        @test interpolate!(similar(u), s, 0.3125) == interpolate!(similar(v), t, 0.3125)
    end
end

@testset "pointwise weights in the unweighted inner product" begin
    w = 0.25
    F(x) = x.^4 ./ 4
    p = EnergyProblem(MatrixLinear([0 1; -1 0]), NoLinear(), x -> w * sum(F(x)),
                      (g,x) -> (g .= w .* x.^3); quad_weight = w,
                      potential_density = F, potential_derivative = x -> x.^3)
    u = [0.5, -0.875]
    s = TimeStepper(p, u; method = IEQCN())
    before = W.energy(p, u)
    step!(u, s, 0.25)
    @test abs(modified_energy(s) - before) < 1e-14
end

@testset "matrix-free and assembled systems" begin
    # Only the product has a shifted solver. IEQ must never request it.
    p, u, _ = example(:cahn_hilliard)
    G, L = p.mobility.matrix, p.linear.matrix
    action(A) = OperatorLinear((y,x) -> mul!(y, A, x), nothing)
    GL = G * L
    shifts = Float64[]
    product = OperatorLinear((y,x) -> mul!(y, GL, x),
                             (y,x,a) -> (push!(shifts, a); y .= (I - a*GL) \ x))
    op = EnergyProblem(action(G), action(L), p.nonlinear_energy, p.nonlinear_gradient!;
                       combined_linear = product, inner = p.inner, quad_weight = p.quad_weight,
                       potential_density = p.potential_density, potential_derivative = p.potential_derivative,
                       dissipative = true)
    for m in methods_to_test
        empty!(shifts)
        expected = endpoint(p, u, m, 1/8, 4)
        @test norm(endpoint(op, u, m, 1/8, 4) - expected) < 1e-13
        if scalar(m)
            @test shifts == vcat(fill(1/64, 2), fill(twostep(m) ? 1/48 : 1/64, 6))
        elseif m isa Union{IEQCN,IEQBDF2}
            @test isempty(shifts)
        else
            @test !isempty(shifts)
        end
    end
    v = copy(u)
    s = TimeStepper(p, v; method = SAVCN())
    step!(v, s, 1/64)
    factor = s.kernel.solver.factor
    step!(v, s, 1/64)
    @test s.kernel.solver.factor === factor
    step!(v, s, 1/32)
    @test s.kernel.solver.factor !== factor
end

@testset "a matrix-free solve spanning several GMRES cycles" begin
    # The same 96 relaxation rates are first hidden inside an operator and
    # then supplied explicitly for an independent pointwise solution.
    rates = collect(1.0:96.0)
    F(x) = x.^4 ./ 4
    equation(L) = EnergyProblem(DiagonalLinear(-1), L, x -> sum(F(x)),
                                (g,x) -> (g .= x.^3); dissipative = true,
                                potential_density = F, potential_derivative = x -> x.^3)
    op = equation(OperatorLinear((y,x) -> (y .= rates .* x), nothing))
    direct = equation(DiagonalLinear(rates))
    for m in (IEQCN(), IEQBDF2())
        u = 0.03 .* sin.(rates)
        v = copy(u)
        s, d = TimeStepper(op, u; method = m), TimeStepper(direct, v; method = m)
        for n in 1:2
            step!(u, s, 1.0)
            step!(v, d, 1.0)
            @test norm(u - v) < 1e-13
            @test abs(modified_energy(s) - modified_energy(d)) < 1e-12
        end
    end
end

@testset "paired fields and mixed products" begin
    u = (x = [0.8], y = [-0.3])
    F(v) = (x = v.x.^4 ./ 4, y = zero(v.y))
    dF(v) = (x = v.x.^3, y = zero(v.y))
    p = EnergyProblem(PairLinear(0, 1, -1, 0), DiagonalLinear(1, 1),
                      v -> sum(F(v).x), (g,v) -> (g.x .= v.x.^3; fill!(g.y, 0));
                      potential_density = F, potential_derivative = dF)
    ode, v, _ = example(:duffing)
    for m in methods_to_test
        fields = deepcopy(u)
        s = TimeStepper(p, fields; method = m)
        for n in 1:8
            step!(fields, s, 1/32)
        end
        @test norm(vcat(fields.x, fields.y) - endpoint(ode, v, m, 1/4, 8)) < 1e-14
    end
    @test W.energy(p, u) ≈ W.energy(ode, v)

    # A nonuniform diagonal does not commute with the matrix.
    A = [1.0 2; 3 4]
    d = [5.0, 7]
    for (G,L,expected) in ((MatrixLinear(A), DiagonalLinear(d), A*Diagonal(d)),
                           (DiagonalLinear(d), MatrixLinear(A), Diagonal(d)*A))
        q = EnergyProblem(G, L, x -> 0.0, (g,x) -> fill!(g, 0))
        @test W.problem_linear(W.adapt_problem(q, v)).matrix == expected
    end
end

@testset "AVF nonlinear solves and quadrature" begin
    # The fixed point for this cubic decay is not contractive at a unit step.
    # Integrating the cubic along the chord gives an independent residual.
    grad!(g,x) = (g .= 10 .* x.^3)
    p = EnergyProblem(DiagonalLinear(-1), grad!; energy = x -> 5sum(t -> t^4, x)/2, dissipative = true)
    calls = Ref(0)
    jac(x) = (calls[] += 1; Diagonal(30 .* x.^2))
    jac!(J,x) = (calls[] += 1; J .= 0; J[1,1] = 30x[1]^2)
    for callback in (nothing, jac, jac!)
        u = [1.0]
        calls[] = 0
        m = AverageVectorField(quad_order = 2, jacobian = callback)
        step!(u, TimeStepper(p, u; method = m), 1.0)
        y = only(u)
        @test abs(y - 1 + 2.5*(y^3 + y^2 + y + 1)) < 1e-14
        @test abs(y) < 1
        @test (calls[] > 0) == (callback !== nothing)
    end
    q, start, _ = example(:duffing)
    E = W.problem_energy(q)
    midpoint = endpoint(q, start, AverageVectorField(quad_order = 1), 1/2, 1)
    exact = endpoint(q, start, AverageVectorField(quad_order = 2), 1/2, 1)
    @test abs(E(midpoint) - E(start)) > 1e-5
    @test abs(E(exact) - E(start)) < 1e-14
    @test TimeStepper(q, start).method isa AverageVectorField
    # An increment below the residual tolerance can still be represented at zero.
    drift = EnergyProblem(DiagonalLinear(-1), (g,x) -> fill!(g, 1.0); energy = sum, dissipative = true)
    tiny = [0.0]
    step!(tiny, TimeStepper(drift, tiny), 1e-18)
    @test only(tiny) ≈ -1e-18

    # A loose iteration limit fails without advancing the clock or the state.
    u = [1.0]
    s = TimeStepper(p, u; method = AverageVectorField(maxiter = 1))
    @test_throws DomainError step!(u, s, 1)
    @test u == [1.0] && current_time(s) == 0
    @test_throws DimensionMismatch step!(u, TimeStepper(p, u; method =
        AverageVectorField(jacobian = x -> zeros(2,2))), 1)
end

@testset "input checks" begin
    u = [1.0]
    grad!(y,x) = (y .= x)
    p = EnergyProblem(DiagonalLinear(-1), grad!; energy = x -> -1.0)
    @test_throws DomainError TimeStepper(p, u; method = SAVCN())
    @test_throws DomainError TimeStepper(p, u; method = SAVBDF2(C0 = 0))
    @test_throws ArgumentError TimeStepper(p, u; method = IEQCN())
    q = EnergyProblem(DiagonalLinear(-1), NoLinear(), sum, grad!; potential_density = identity)
    @test_throws ArgumentError TimeStepper(q, u; method = IEQBDF2())
    q = EnergyProblem(DiagonalLinear(-1), NoLinear(), sum, grad!;
                      potential_density = identity, potential_derivative = identity)
    @test_throws DomainError TimeStepper(q, [-1.0]; method = IEQBDF2())
    @test_throws ArgumentError EnergyProblem(DiagonalLinear(-1), NoLinear(), sum, grad!; quad_weight = 0)
    @test_throws ArgumentError RelaxedSAV(base = :euler)
    @test_throws ArgumentError SAVCN(C0 = Inf)
    @test_throws ArgumentError AverageVectorField(quad_order = 0)
    @test_throws ArgumentError AverageVectorField(tol = 0)
    @test_throws ArgumentError AverageVectorField(maxiter = 0)
    @test_throws ArgumentError TimeStepper(SemilinearProblem((g,x,t) -> (g .= x)), u; method = SAVCN())
    @test_throws ArgumentError TimeStepper(p, u; method = LawsonRK4())
    @test_throws ArgumentError sav_variable(TimeStepper(q, u; method = IEQCN()))
    @test_throws ArgumentError modified_energy(TimeStepper(p, u))
    for bad in ((g,x) -> fill!(x, 0), (g,x) -> nothing)
        eq = EnergyProblem(DiagonalLinear(-1), bad; energy = sum)
        @test_throws ArgumentError step!(u, TimeStepper(eq, u), 1.0)
        @test u == [1.0]
    end
end

end
