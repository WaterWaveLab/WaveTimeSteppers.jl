# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module LieGroupTests

using Test, WaveTimeSteppers, DoubleFloats, LinearAlgebra

const RK = (RKMK2(), RKMK3(), RKMK4(), RKMK4(retract = :cayley))
const MAGNUS = (Magnus2(), Magnus4(), Magnus6(), CommutatorFree4())
const FRAMES = (StiefelMidpoint(), StiefelRKMK4(), StiefelRKMK4(retract = :cayley),
                StiefelCayley(2), StiefelCayley(4))

eye(T, n, k = n) = Matrix{T}(I, n, k)
# Allow for several dozen small matrix operations and accumulated roundoff.
roundoff(T) = T === BigFloat ? big"1e-65" : 128 * eps(T)

function algebra_checks(T)
    tol = roundoff(T)
    x, y = T[1, -2, 3], T[2, 1, -1]
    X, Y = hat_so3(x), hat_so3(y)
    @test vee_so3(X) == x
    @test X * y == cross(x, y)
    @test commutator(X, Y) == hat_so3(cross(x, y))
    C = copy(X)
    @test commutator!(C, C, Y) === C
    @test C == X*Y - Y*X
    @test commutator!(similar(X), Y, X) == -C
    # Independent Rodrigues formula, Iserles et al. (2000), (B.6).
    θ = sqrt(T(14))
    exact = I + (sin(θ)/θ)*X + ((1 - cos(θ))/θ^2)*X^2
    E = matrix_exp(X)
    @test eltype(E) === T
    @test norm(E - exact) < tol
    @test norm(E'*E - I) < tol
    @test matrix_exp(zero(X)) == I
    @test matrix_exp(T[0 16; 0 0]) == T[1 16; 0 1]
    dirty = fill(T(NaN), 2, 2)
    @test WaveTimeSteppers.lie_exp!(dirty, T[0 16; 0 0], copy(dirty)) == T[1 16; 0 1]
    # A nondiagonal unitary example exercises complex arithmetic.
    Z = Complex{T}[0 im; im 0]
    @test norm(matrix_exp(Z) - (cos(one(T))*I + sin(one(T))*Z)) < tol
    @test eltype(matrix_exp(Z)) === Complex{T}
    @test norm(cayley_map(Z) - (I - Z/2) \ (I + Z/2)) < tol
    G = cayley_map(X)
    @test eltype(G) === T
    @test norm(G - (I + (4X + 2X^2)/(4 + θ^2))) < tol
    @test norm(G'*G - I) < tol
    @test abs(det(G) - 1) < tol
    @test norm(dcayinv(X,Y) - (I-X/2)*Y*(I+X/2)) < tol
    @test norm(vee_so3(dcayinv(X,Y)) - (y - X*y/2 + x*dot(x,y)/4)) < tol
    # In vector form ad_X acts as X. These independent powers check
    # the truncation boundary, vanishing odd terms and Bernoulli signs.
    v = y - X*y/2
    @test dexpinv(X, Y, 1) == Y
    @test dexpinv(X, Y, 2) == hat_so3(v)
    v += (X^2*y)/12
    @test norm(dexpinv(X, Y) - hat_so3(v)) < tol
    @test dexpinv(X, Y, 3) == dexpinv(X, Y, 4)
    v -= (X^4*y)/720
    @test norm(dexpinv(X, Y, 6) - hat_so3(v)) < tol
    v += (X^6*y)/30240
    @test norm(dexpinv(X, Y, 8) - hat_so3(v)) < tol
    @test abs(orthogonality_error(T[1 1; 0 1; 0 0]) - (1 + sqrt(T(5)))/2) < tol
    @test symplectic_frame_error(eye(T, 4)[:, [1,3]]) == one(T)
end

# With R = Rz(t) Rx(t), direct differentiation gives R′ Rᵀ =
# hat((cos t, sin t, 1)). Its first column also gives a nonlinear test.
function turning!(A, t)
    s, c = sincos(t)
    A[1,1] = A[2,2] = A[3,3] = 0
    A[1,2], A[2,1] = -1, 1
    A[1,3], A[3,1] = s, -s
    A[2,3], A[3,2] = -c, c
end
turning!(A, Y, t) = copyto!(A, hat_so3((Y[1,1], Y[2,1], 1)))
function turn(t)
    s, c = sincos(t)
    return [c -s*c s*s; s c*c -c*s; 0 s c]
end

function march!(Y, p, m, n)
    s = TimeStepper(p, Y; method = m)
    for _ in 1:n
        step!(Y, s, 1/n)
    end
    return Y
end

function orders(errors, order)
    @test all(isfinite, errors)
    for j in 2:length(errors)
        @test abs(log2(errors[j-1] / errors[j]) - order) < 0.15
    end
end

function rotation_checks(m, p, expected)
    @test method_order(m) == expected
    @test !has_error_estimate(m)
    errors = map((8, 16, 32)) do n
        R = march!(eye(Float64, 3), p, m, n)
        @test orthogonality_error(R) < 1e-14
        @test abs(det(R) - 1) < 1e-14
        norm(R - turn(1.0))
    end
    orders(errors, expected)
end

# The Hamiltonian blocks have symmetric off-diagonal blocks and opposite
# transposed diagonal blocks. The t-dependent part does not commute with A(0).
const H = [1.0 2 3 -1; -1 2 -1 1; 1 -2 -1 1; -2 1 -2 -2] / 3
function hamiltonian!(A, t)
    A .= [1 2 3 -1; -1 2 -1 1; 1 -2 -1 1; -2 1 -2 -2]
    A ./= 3
    A[1,1] += t
    A[3,3] -= t
end
canonical(T) = T[0 0 1 0; 0 0 0 1; -1 0 0 0; 0 -1 0 0]

function symmetric_checks(m, T)
    p = LinearNonautonomousProblem(hamiltonian!)
    Y, J = eye(T, 4), canonical(T)
    s = TimeStepper(p, Y; method = m)
    for _ in 1:8
        step!(Y, s, one(T)/16)
    end
    @test norm(Y' * J * Y - J) < roundoff(T)
    @test norm(Y - I) > 1/10
    for _ in 1:8
        step!(Y, s, -one(T)/16)
    end
    @test norm(Y - I) < roundoff(T)
    @test iszero(current_time(s))
end

# Inverse attitude Q = Rᵀ and body momentum Π = Q P for fixed space
# momentum P. See Hairer, Lubich and Wanner (2006), VII.(5.4)–(5.12).
# Midpoint conserves the quadratic energy in Q for this skew field.
function body_checks(T)
    P, moments = T[1, 2, -1], T[2, 3, 4]
    kinetic(Q) = dot(Q*P, (Q*P) ./ moments)/2
    spin!(S, Q, t) = copyto!(S, -hat_so3((Q*P) ./ moments))
    p = StiefelProblem(spin!; mode = :skew)
    Q = eye(T, 3)
    e = kinetic(Q)
    s = TimeStepper(p, Q; method = StiefelMidpoint())
    for _ in 1:16
        step!(Q, s, one(T)/16)
    end
    @test norm(Q*P - P) > 1/10
    @test orthogonality_error(Q) < roundoff(T)
    @test abs(det(Q) - 1) < roundoff(T)
    @test abs(norm(Q*P) - norm(P)) < roundoff(T)
    @test abs(kinetic(Q) - e) < roundoff(T)
    for _ in 1:16
        step!(Q, s, -one(T)/16)
    end
    @test norm(Q - I) < roundoff(T)
    if T === Float64
        problem = LieGroupProblem(spin!; energy = kinetic)
        errors = map((8, 16, 32)) do n
            X = march!(eye(T, 3), problem, RKMK4(), n)
            @test abs(norm(X*P) - norm(P)) < 1e-14
            abs(WaveTimeSteppers.energy(problem, X) - e)
        end
        @test errors[3] < errors[2] < errors[1]
    end
end

# The open Toda chain in Flaschka variables, Hairer et al. (2006),
# X.(1.18). The three power sums determine the characteristic polynomial.
function toda!(A, Y, t)
    fill!(A, 0)
    for i in 1:2
        A[i,i+1], A[i+1,i] = Y[i,i+1], -Y[i,i+1]
    end
end
function toda_checks(T, m)
    Y = T[1 1 0; 1 -1 2; 0 2 3] / 4
    start = copy(Y)
    p = LieGroupProblem(toda!; action = :adjoint)
    march!(Y, p, m, 32)
    @test norm(Y - start) > 1/10
    @test norm(Y - Y') < roundoff(T)
    for j in 1:3
        @test abs(tr(Y^j) - tr(start^j)) < roundoff(T)
    end
    if T === Float64
        @test maximum(abs, eigvals(Symmetric(Y)) - eigvals(Symmetric(start))) < 1e-14
    end
end

function frame_checks(m, order, symplectic)
    # The principal-angle sine is the norm of the difference of projectors.
    # Independently propagate the full system using the standard library,
    # then factor the result once at the final time.
    p = StiefelProblem((A, Q, t) -> copyto!(A, H); symplectic, track_R = true)
    exact = qr(exp(H)[:, 1:2])
    V = Matrix(exact.Q)
    growth = log.(abs.(diag(exact.R)))
    @test method_order(m) == order
    @test !has_error_estimate(m)
    errors = map((16, 32, 64)) do n
        Q, z = march!((eye(Float64,4,2), zeros(2)), p, m, n)
        @test orthogonality_error(Q) < 1e-14
        if symplectic
            @test symplectic_frame_error(Q) < 1e-14
        end
        (opnorm(Q*Q' - V*V'), norm(z - growth))
    end
    orders(first.(errors), order)
    orders(last.(errors), order)
    @test first(errors[end]) < (order == 2 ? 1e-4 : 1e-8)
end

function precision_frames(T)
    A = T[1 2 3 -1; -1 2 -1 1; 1 -2 -1 1; -2 1 -2 -2] / 3
    J = canonical(T)
    p = StiefelProblem((B, Q, t) -> copyto!(B, A); symplectic = true)
    C = cayley_map(A)
    @test norm(C' * J * C - J) < roundoff(T)
    for m in FRAMES
        Q = march!(eye(T, 4, 2), p, m, 16)
        @test eltype(Q) === T
        @test norm(Q[3:4, :]) > 1/10
        @test symplectic_frame_error(Q) < roundoff(T)
    end
end

function right_action(m)
    left = LinearNonautonomousProblem(turning!)
    right = LinearNonautonomousProblem(; action = :right) do A, t
        turning!(A, t)
        A .*= -1
    end
    X = [1.0 3; 2 -1; 0 2]
    L = march!(copy(X), left, m, 8)
    R = march!(copy(transpose(X)), right, m, 8)
    @test norm(L - R') < 1e-14
end

function restart_checks(p, m, initial)
    samples = [0.0, 1/16, 0.155, 0.5, 0.925, 1.0]
    y = deepcopy(initial)
    full = evolve!(y, p, 1; step = 1/8, method = m, saveat = samples)
    x = deepcopy(initial)
    first = evolve!(x, p, 1; step = 1/8, method = m, saveat = samples, stop_after = 3)
    @test first.restart isa EvolutionRestart
    second = evolve!(x, p, first.restart)
    @test isequal(y, x)
    @test isequal(full.samples, vcat(first.samples, second.samples))
    @test full.sample_times == vcat(first.sample_times, second.sample_times) == samples
    @test full.evaluations == first.evaluations + second.evaluations
    @test full.accepted == first.accepted + second.accepted == 8
    @test full.rejected == 0
    s = full.stepper
    before = deepcopy(y)
    @test isequal(interpolate!(deepcopy(y), s, 0.925), full.samples[end-1])
    @test isequal(interpolate!(deepcopy(y), s, 1), before)
    @test isequal(y, before)
    @test current_time(s) == 1
    without = deepcopy(initial)
    uninterrupted = evolve!(without, p, 1; step = 1/8, method = m)
    @test isequal(without, y)
    @test isequal(step!(y, s, 1/8), step!(without, uninterrupted.stepper, 1/8))
end

function hot_step(m, p, u)
    s = TimeStepper(p, u; method = m)
    step!(u, s, 1/8)
    step!(u, s, 1/16)
    return @allocated step!(u, s, 1/32)
end

@testset verbose = true "Lie groups and frames" begin
    @testset "Matrix identities in $T" for T in (Float32, Float64, Double64, BigFloat)
        algebra_checks(T)
    end
    @testset "Rotation with a moving axis" begin
        p = LinearNonautonomousProblem(turning!)
        for (m, order) in zip(RK, (2, 3, 4, 4))
            rotation_checks(m, LieGroupProblem(turning!), order)
            rotation_checks(m, p, order)
        end
        for (m, order) in zip(MAGNUS, (2, 4, 6, 4))
            rotation_checks(m, p, order)
        end
    end
    @testset "Hamiltonian flow, rigid body and Toda spectrum in $T" for T in (Float64, BigFloat)
        for m in MAGNUS
            symmetric_checks(m, T)
        end
        body_checks(T)
        for m in (RKMK4(), RKMK4(retract = :cayley))
            toda_checks(T, m)
        end
    end
    @testset "Noncommuting products and the right action" begin
        for m in (RK..., MAGNUS...)
            right_action(m)
        end
        # For constant A, each CF4 exponent must give half the increment.
        p = LinearNonautonomousProblem((A, t) -> fill!(A, -1))
        @test march!([1.0], p, CommutatorFree4(), 1) ≈ [exp(-1)]
        for m in (RKMK4(), RKMK4(retract = :cayley))
            p = LieGroupProblem(; action = :right) do A, Y, t
                turning!(A, transpose(Y), t)
                A .*= -1
            end
            @test march!(eye(Float64, 3), p, m, 8) ≈
                  march!(eye(Float64, 3), LieGroupProblem(turning!), m, 8)'
        end
        # Similarity must use the inverse even for a nonorthogonal map.
        A = [0.0 1; 0 0]
        p = LinearNonautonomousProblem((B, t) -> copyto!(B, A); action = :adjoint)
        X = [2.0 0; 0 -1]
        @test march!(copy(X), p, Magnus4(), 2) == (I+A)*X*(I-A)
        # The action receives Ω itself and its state may be a vector.
        action(Ω, y) = exp(Ω) * y
        p = LieGroupProblem((A, y, t) -> turning!(A, t); action)
        @test march!([1.0, 0, 0], p, RKMK4(), 16) ≈ turn(1.0)[:, 1] atol=2e-7
        p = LinearNonautonomousProblem(turning!; action)
        @test march!([1.0, 0, 0], p, CommutatorFree4(), 16) ≈ turn(1.0)[:, 1] atol=2e-7
        # A complex two-mode system with a purely imaginary generator.
        p = LinearNonautonomousProblem((A, t) -> (A .= [0 im; im 0]))
        @test march!(ComplexF64[1,0], p, Magnus6(), 8) ≈ [cos(1), im*sin(1)]
    end
    @testset "Continuous QR, subspaces and logarithmic growth" begin
        for (m, order) in zip(FRAMES, (2, 4, 4, 2, 4)), symplectic in (false, true)
            frame_checks(m, order, symplectic)
        end
        for T in (Float32, Float64, Double64, BigFloat)
            precision_frames(T)
        end
        # Diagonal growth through a range where exp(1000) would overflow.
        p = StiefelProblem((A, Q, t) -> (A .= [1000 1; 0 -900]); track_R = true)
        for m in FRAMES
            Q, z = march!((eye(Float64, 2), zeros(2)), p, m, 1)
            @test Q == I
            @test z ≈ [1000, -900]
        end
        # A nontrivial rectangular tangent, with both in-plane and normal motion.
        S = hat_so3([1.0, -0.5, 0.25])
        p = StiefelProblem((F, Q, t) -> mul!(F, S, Q); mode = :tangent)
        Q = eye(Float64, 3, 2)
        @test march!(copy(Q), p, StiefelRKMK4(), 32) ≈ exp(S)*Q atol=2e-7
        J = canonical(Float64)
        p = StiefelProblem((F, Q, t) -> mul!(F, J, Q); mode = :tangent, symplectic = true)
        Q = eye(Float64, 4, 2)
        @test march!(copy(Q), p, StiefelRKMK4(), 8) ≈ exp(J)*Q
        # A nonlinear midpoint solve must reverse both frame and logarithms.
        p = StiefelProblem((A, Q, t) -> hamiltonian!(A, t); symplectic = true, track_R = true)
        u = (copy(Q), zeros(2))
        s = TimeStepper(p, u; method = StiefelMidpoint())
        for h in (1/16, -1/16), _ in 1:8
            step!(u, s, h)
        end
        @test norm(u[1] - Q) < 1e-14
        @test norm(u[2]) < 1e-14
    end
    @testset "Samples, restarts and steps without allocations" begin
        linear = LinearNonautonomousProblem(turning!; model = :turn)
        for m in MAGNUS
            restart_checks(linear, m, [1.0, 2, 3])
            @test hot_step(m, linear, eye(Float64, 3)) == 0
        end
        p = LieGroupProblem(toda!; action = :adjoint)
        for m in RK
            restart_checks(p, m, [1.0 2 0; 2 3 1; 0 1 -2])
            @test hot_step(m, p, [1.0 2 0; 2 3 1; 0 1 -2]) == 0
        end
        p = StiefelProblem((A, Q, t) -> copyto!(A, H); symplectic = true, track_R = true)
        for m in FRAMES
            restart_checks(p, m, (eye(Float64, 4, 2), zeros(2)))
            @test hot_step(m, p, (eye(Float64, 4, 2), zeros(2))) == 0
        end
        for m in MAGNUS
            r = evolve!([1.0, 0, 0], linear, 1; method = m, step = 1/8)
            @test r.evaluations == 8 * (method_order(m) ÷ 2)
            @test_throws ArgumentError evolve!(copy(r.restart.state), LinearNonautonomousProblem(turning!), r.restart)
        end
    end
    @testset "Defaults, precision and rejected inputs" begin
        Q = eye(Float64, 3)
        lin = LinearNonautonomousProblem(turning!)
        p = LieGroupProblem(turning!; retract = :cayley)
        @test TimeStepper(lin, Q).method == Magnus4()
        @test TimeStepper(p, Q).method == RKMK4()
        @test TimeStepper(StiefelProblem(turning!), Q).method == StiefelRKMK4()
        @test march!(copy(Q), p, RKMK4(), 5) ==
              march!(copy(Q), LieGroupProblem(turning!), RKMK4(retract = :cayley), 5)
        @test march!(copy(Q), p, RKMK4(retract = :exp), 5) ==
              march!(copy(Q), LieGroupProblem(turning!), RKMK4(), 5)
        for T in (Float32, Double64, BigFloat)
            @test eltype(march!(eye(T, 3), lin, Magnus6(), 8)) === T
            @test orthogonality_error(march!(eye(T, 3), p, RKMK4(), 8)) < roundoff(T)
        end
        @test_throws ArgumentError TimeStepper(p, Q; method = Magnus4())
        @test_throws ArgumentError TimeStepper(lin, Q; method = StiefelMidpoint())
        @test_throws ArgumentError TimeStepper(lin, Q; method = LawsonRK4())
        @test_throws ArgumentError TimeStepper(SemilinearProblem(turning!), Q; method = RKMK3())
        @test_throws ArgumentError adaptive_step!(Q, TimeStepper(p, Q), 0.1)
        @test_throws ArgumentError evolve!(Q, p, 1.0)
        @test_throws ArgumentError Relaxation(RKMK4())
        @test_throws ArgumentError LieGroupProblem(turning!; action = :bad)
        @test_throws ArgumentError RKMK4(retract = :bad)
        @test_throws ArgumentError StiefelCayley(3)
        @test_throws ArgumentError StiefelProblem(turning!; mode = :tangent, track_R = true)
        @test_throws ArgumentError TimeStepper(StiefelProblem(turning!; track_R = true), Q)
        @test_throws DimensionMismatch TimeStepper(StiefelProblem(turning!; symplectic = true), Q)
        @test_throws DimensionMismatch TimeStepper(LieGroupProblem(turning!; action = :right), ones(3))
        @test_throws DimensionMismatch TimeStepper(LieGroupProblem(turning!; action = :adjoint), ones(3, 2))
        @test_throws DimensionMismatch symplectic_frame_error(Q)
        @test_throws DimensionMismatch matrix_exp(zeros(3, 2))
        @test_throws DomainError matrix_exp(fill(Inf, 2, 2))
        @test_throws SingularException cayley_map(2Q)
        @test_throws DimensionMismatch commutator(Q, ones(2, 2))
        @test_throws ArgumentError dexpinv(Q, Q, 0)
        @test_throws DimensionMismatch hat_so3([1,2])
        @test_throws DimensionMismatch vee_so3(zeros(2, 2))
        for f in ((A, Y, t) -> (A[1,1] = 1), (A, Y, t) -> (fill!(Y, 0); fill!(A, 0)))
            @test_throws ArgumentError step!(Q, TimeStepper(LieGroupProblem(f), Q), 0.1)
            @test Q == I
        end
        bad = StiefelProblem((A, Q, t) -> copyto!(A, Q); mode = :tangent)
        @test_throws ArgumentError step!(Q, TimeStepper(bad, Q), 0.1)
        @test_throws ArgumentError step!(2Q, TimeStepper(bad, Q), 0.1)
        bad = StiefelProblem((A, Q, t) -> fill!(A, 1); symplectic = true)
        X = eye(Float64, 4, 2)
        @test_throws ArgumentError step!(X, TimeStepper(bad, X), 0.1)
        # Force the midpoint iteration into a two-cycle. A failed trial
        # must leave the state and clock unchanged.
        p = StiefelProblem(; mode = :skew) do A, Q, t
            ω = Q[2,1] > 0 ? -1 : 1
            A .= [0 -ω; ω 0]
        end
        X = eye(Float64, 2)
        s = TimeStepper(p, X; method = StiefelMidpoint())
        @test_throws DomainError step!(X, s, 0.1)
        @test X == I
        @test current_time(s) == 0
    end
end

end # module
