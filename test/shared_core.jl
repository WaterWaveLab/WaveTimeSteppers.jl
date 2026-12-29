# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Shared quadrature rules, spectral integration matrices, Gauss-Legendre tableaux,
# and generic linear operators (MatrixLinear, OperatorLinear, solve_shifted!).

module SharedCoreTests

using LinearAlgebra, Test, WaveTimeSteppers
using DoubleFloats: Double64

@testset "Gauss-Legendre, Lobatto and right Radau quadrature across precisions" begin
    for T in (Float32, Float64, Double64, BigFloat)
        tol = T === Float32 ? 1f-5 : T === Float64 ? 1e-13 : T === Double64 ? 1e-28 : big"1e-65"
        for m in 1:6
            x, w = WaveTimeSteppers.gauss_legendre(T, m)
            @test eltype(x) === T && eltype(w) === T
            @test issorted(x) && all(xi -> zero(T) < xi < one(T), x)
            @test all(>(zero(T)), w)
            for p in 0:(2m - 1)
                exact = one(T) / T(p + 1)
                @test abs(sum(w .* (x .^ p)) - exact) <= tol * (1 + abs(exact))
            end
        end
        for m in 2:6
            x, w = WaveTimeSteppers.gauss_lobatto(T, m)
            @test eltype(x) === T && eltype(w) === T
            @test x[1] == zero(T) && x[end] == one(T) && issorted(x)
            @test all(>(zero(T)), w)
            for p in 0:(2m - 3)
                exact = one(T) / T(p + 1)
                @test abs(sum(w .* (x .^ p)) - exact) <= tol * (1 + abs(exact))
            end
        end
        for m in 1:6
            x, w = WaveTimeSteppers.gauss_radau_right(T, m)
            @test eltype(x) === T && eltype(w) === T
            @test x[end] == one(T) && issorted(x)
            @test all(>(zero(T)), w)
            for p in 0:(2m - 2)
                exact = one(T) / T(p + 1)
                @test abs(sum(w .* (x .^ p)) - exact) <= tol * (1 + abs(exact))
            end
        end
    end
end

@testset "Laguerre zeros, Gauss-Laguerre quadrature and generalized Laguerre polynomials" begin
    for T in (Float32, Float64, Double64, BigFloat)
        tol = T === Float32 ? 1f-4 : T === Float64 ? 1e-12 : T === Double64 ? 1e-27 : big"1e-62"
        for m in 1:6
            r = WaveTimeSteppers.laguerre_zeros(T, m)
            @test length(r) == m && issorted(r) && all(>(zero(T)), r)
            x, w = WaveTimeSteppers.gauss_laguerre(T, m)
            @test maximum(abs.(x .- r)) <= tol * (1 + maximum(r))
            for p in 0:(2m - 1)
                exact = T(factorial(big(p)))
                @test abs(sum(w .* (x .^ p)) - exact) <= tol * (1 + exact)
            end
            for ri in r
                @test abs(WaveTimeSteppers.generalized_laguerre(m, zero(T), ri)) <= tol * (1 + ri^m)
            end
        end
        # Closed-form check for L_3^(alpha)(x)
        x0 = T(7) / T(5)
        alpha = T(3) / T(2)
        expected = ((alpha + 1) * (alpha + 2) * (alpha + 3)) / 6 -
                   ((alpha + 2) * (alpha + 3)) * x0 / 2 +
                   (alpha + 3) * x0^2 / 2 - x0^3 / 6
        @test abs(WaveTimeSteppers.generalized_laguerre(3, alpha, x0) - expected) <= tol * 10
    end
end

@testset "Spectral integration matrices and symplectic Gauss-Legendre tableaux" begin
    for T in (Float32, Float64, Double64, BigFloat)
        tol = T === Float32 ? 1f-5 : T === Float64 ? 1e-13 : T === Double64 ? 1e-27 : big"1e-64"
        for nodes_fn in (WaveTimeSteppers.gauss_legendre, WaveTimeSteppers.gauss_lobatto, WaveTimeSteppers.gauss_radau_right)
            m = 4
            t, _ = nodes_fn(T, m)
            S = WaveTimeSteppers.spectral_integration_matrix(t)
            for p in 0:(m - 1)
                exact = (t .^ (p + 1)) ./ T(p + 1)
                @test maximum(abs.(S * (t .^ p) .- exact)) <= tol * (1 + maximum(exact))
            end
        end
        for s in 1:4
            c, A, b = WaveTimeSteppers.gauss_legendre_tableau(T, s)
            @test length(b) == s && length(c) == s && size(A) == (s, s)
            # Row sums equal c and weights sum to 1
            @test maximum(abs.(vec(sum(A; dims = 2)) .- c)) <= tol
            @test abs(sum(b) - one(T)) <= tol
            # Symplectic condition b_i a_ij + b_j a_ji = b_i b_j
            symp = [b[i] * A[i, j] + b[j] * A[j, i] - b[i] * b[j] for i in 1:s, j in 1:s]
            @test maximum(abs, symp) <= tol
            # Stage order C(s)
            for q in 1:s
                lhs = A * (c .^ (q - 1))
                rhs = (c .^ q) ./ T(q)
                @test maximum(abs.(lhs .- rhs)) <= tol
            end
        end
    end
end

@testset "MatrixLinear, OperatorLinear and solve_shifted! across all LinearPart types" begin
    A = [-3.0 1.2 0.0; -0.5 -2.0 0.7; 0.1 -0.4 -5.0]
    Lmat = MatrixLinear(A)
    rhs = [1.5, -0.7, 2.3]
    out = similar(rhs)
    cache = WaveTimeSteppers.ShiftedCache(Float64)

    # Apply and add
    WaveTimeSteppers.apply_linear!(out, Lmat, rhs)
    @test out ≈ A * rhs rtol = 1e-14
    acc = copy(rhs)
    WaveTimeSteppers.add_linear!(acc, 0.25, Lmat, rhs)
    @test acc ≈ rhs .+ 0.25 .* (A * rhs) rtol = 1e-14

    # Shifted solve with cache reuse and invalidation on new alpha
    for α in (0.1, 0.1, 0.25, -0.05)
        WaveTimeSteppers.solve_shifted!(out, Lmat, α, rhs; cache)
        @test (I - α * A) * out ≈ rhs rtol = 1e-14
    end

    # Complex MatrixLinear
    Ac = [-1.0 + 4.0im 0.3; -0.2im -2.0 - 3.0im]
    Lc = MatrixLinear(Ac)
    rhsc = ComplexF64[1.0 - 0.5im, 0.2 + 0.8im]
    outc = similar(rhsc)
    WaveTimeSteppers.solve_shifted!(outc, Lc, 0.2, rhsc; cache = WaveTimeSteppers.ShiftedCache(ComplexF64))
    @test (I - 0.2 * Ac) * outc ≈ rhsc rtol = 1e-14

    # OperatorLinear
    Lop = OperatorLinear(
        (y, x) -> mul!(y, A, x),
        (y, b, α) -> (y .= (I - α * A) \ b);
        growth = (-6.0, 0.0),
    )
    WaveTimeSteppers.apply_linear!(out, Lop, rhs)
    @test out ≈ A * rhs rtol = 1e-14
    WaveTimeSteppers.solve_shifted!(out, Lop, 0.15, rhs; cache)
    @test (I - 0.15 * A) * out ≈ rhs rtol = 1e-14

    # DiagonalLinear and PairLinear shifted solves
    λ = ComplexF64[-2.0 + 3.0im, -0.5 - 10.0im, 0.0]
    Ldiag = DiagonalLinear(λ)
    u_d = ComplexF64[1.0 + 0.2im, -0.3 + 0.7im, 2.0]
    out_d = similar(u_d)
    WaveTimeSteppers.solve_shifted!(out_d, Ldiag, 0.2, u_d; cache = WaveTimeSteppers.ShiftedCache(ComplexF64))
    @test out_d ≈ u_d ./ (1 .- 0.2 .* λ) rtol = 1e-14

    a11, a12, a21, a22 = [-1.0, -0.2], [2.0, 0.5], [-3.0, -1.5], [-0.5, -2.0]
    Lpair = PairLinear(a11, a12, a21, a22)
    up = ([1.0, -0.5], [0.3, 2.0])
    outp = (similar(up[1]), similar(up[2]))
    WaveTimeSteppers.solve_shifted!(outp, Lpair, 0.1, up; cache)
    for j in 1:2
        M = [1 - 0.1 * a11[j]  -0.1 * a12[j]; -0.1 * a21[j]  1 - 0.1 * a22[j]]
        @test M * [outp[1][j], outp[2][j]] ≈ [up[1][j], up[2][j]] rtol = 1e-14
    end

    # NoLinear shifted solve copies rhs
    WaveTimeSteppers.solve_shifted!(out, NoLinear(), 0.3, rhs; cache)
    @test out == rhs

    # Lawson and ETD cleanly reject MatrixLinear and OperatorLinear
    prob_mat = SemilinearProblem((r, u, t) -> fill!(r, 0), Lmat)
    prob_op = SemilinearProblem((r, u, t) -> fill!(r, 0), Lop)
    for prob in (prob_mat, prob_op), method in (ETDRK43(), LawsonDP54())
        @test_throws ArgumentError TimeStepper(prob, copy(rhs); method)
    end
end

@testset "extreme scales, equilibria and early guards" begin
    z!(r, u, t) = fill!(r, 0)

    # Adaptive Taylor error estimator must not underflow h^order before multiplying c_order.
    p_tay = SemilinearProblem(z!, DiagonalLinear(-2000))
    u_tay = Float32[1e-20]
    s_tay = TimeStepper(p_tay, u_tay; method = TaylorMethod())
    stats_tay = adaptive_step!(u_tay, s_tay, 1/256; rtol = 1f-5, atol = 1f-30)
    @test stats_tay.rejected >= 1
    @test isapprox(u_tay[1] / 1f-20, exp(-2000 * stats_tay.taken); rtol = 1f-3)

    # Homogeneous scaling at tiny amplitudes across GaussLegendreRK, AVF, PreissmannBox and SDC.
    for a in (1f-10, 1e-20)
        p_lin = SemilinearProblem(z!, DiagonalLinear(-100))
        q_avf = EnergyProblem(DiagonalLinear(-1), (r, u) -> (r .= 100 .* u);
                              energy = u -> 50 * sum(abs2, u), dissipative = true)
        u1 = [a]; step!(u1, TimeStepper(p_lin, u1; method = GaussLegendreRK(1)), 1)
        @test isapprox(u1[1] / a, -49 / 51; rtol = 1e-4)
        u2 = [a]; step!(u2, TimeStepper(p_lin, u2; method = GaussLegendreRK(2)), 1)
        @test isapprox(u2[1] / a, 9412 / 10612; rtol = 1e-4)
        ua = [a]; step!(ua, TimeStepper(q_avf, ua; method = AverageVectorField()), 1)
        @test isapprox(ua[1] / a, -49 / 51; rtol = 1e-5)
        J = [0 -1; 1 0]
        box = MultiSymplecticProblem(J, J, (g, x) -> fill!(g, 0); dx = 1)
        Z = [a zero(a) zero(a); zero(a) zero(a) zero(a)]
        step!(Z, TimeStepper(box, Z; method = PreissmannBox()), 1)
        @test isapprox(Z[1, 2], a; rtol = 1e-5) && abs(Z[1, 1]) <= 1e-5 * abs(a)
        us = [a]
        step!(us, TimeStepper(SemilinearProblem((r, u, t) -> (r .= .-u)), us;
              method = SDC(nodes = :radau, num_nodes = 1, sweeps = 0, scheme = :implicit)), 1/4)
        @test isapprox(us[1] / a, 4 / 5; rtol = 1e-5)
    end

    # IMEX-ARS stiff equilibrium preservation (L = -k, N = k, u = 1) without cancellation.
    for k in (1f8, 1e16)
        p_eq = SemilinearProblem((r, x, t) -> fill!(r, k), DiagonalLinear(-k))
        for m in (IMEXEuler(), IMEXARS222(), IMEXARS232(), IMEXARS233(), IMEXARS343(), IMEXARS443())
            u_eq = [one(k)]
            step!(u_eq, TimeStepper(p_eq, u_eq; method = m), 1)
            @test u_eq[1] == one(k)
        end
    end

    # Pivoted PairLinear shifted solve avoids determinant overflow at 1f20.
    p_pair = SemilinearProblem((r, u, t) -> foreach(a -> fill!(a, 0), r),
                               PairLinear(-1f20, 0f0, 0f0, -1f20))
    u_pair = (Float32[1], Float32[1])
    step!(u_pair, TimeStepper(p_pair, u_pair; method = IMEXEuler()), 1f0)
    @test isapprox(u_pair[1][1], 1f-20; rtol = 1f-5) && isapprox(u_pair[2][1], 1f-20; rtol = 1f-5)

    # Dense ParaExp rejects substeps that collapse to zero in Float32 precision.
    p_pe = SemilinearProblem((r, u, t) -> fill!(r, 1f30), MatrixLinear(zeros(1, 1)))
    for m in (ETDRK4(), LawsonRK4(), ClassicalRK4())
        @test_throws ArgumentError paraexp!(Float32[0], p_pe, 1e-50, ParaExp(m; slices = 1, substeps = 1))
    end

    # matrix_exp preserves Jordan block exp(-1) via trace shift and rejects catastrophic squaring loss.
    for a in (1f8, 1e16)
        E = matrix_exp([-one(a) a; zero(a) -one(a)])
        @test isapprox(E[1, 1], exp(-one(a)); rtol = 1e-5)
        @test isapprox(E[1, 2], a * exp(-one(a)); rtol = 1e-5)
    end
    @test_throws DomainError matrix_exp(Float32[0 -1f20; 1f20 0])
    @test_throws DomainError matrix_exp(Float64[0 -1e20; 1e20 0])

    # repr round-trip for all energy-stable and geometric methods.
    for m in (SAVCN(), SAVBDF2(), RelaxedSAV(), RelaxedSAV(base = :bdf2, C0 = 2.5),
              IEQCN(), IEQBDF2(), AverageVectorField(), GaussLegendreRK(), PreissmannBox())
        @test Core.eval(@__MODULE__, Meta.parse(repr(m))) == m
    end

    # Early guards on unsupported combinations, skew MatrixLinear relaxation, abs(TaylorJet), ParaExp probes.
    @test_throws ArgumentError TimeStepper(LieGroupProblem((A, Y, t) -> fill!(A, 1)), [1.0]; method = SDC())
    @test_throws ArgumentError TimeStepper(LieGroupProblem((A, Y, t) -> fill!(A, 1)), [1.0]; method = TaylorMethod())
    @test_throws ArgumentError TimeStepper(LieGroupProblem((A, Y, t) -> fill!(A, 1)), [1.0]; method = LaguerreStep(3))
    @test_throws ArgumentError TimeStepper(PartitionedProblem((r, q, p, t) -> copyto!(r, p),
                                                              (r, q, p, t) -> (r .= .-q)), ([1.0], [0.0]); method = SDC())
    @test_throws ArgumentError TimeStepper(SemilinearProblem(z!, MatrixLinear([-1.0;;]); noise = WhiteNoise(1.0)),
                                           [1.0]; method = SSPRK33())
    @test_throws ArgumentError OperatorLinear(nothing, copyto!)
    op_apply = OperatorLinear(copyto!, nothing)
    @test string(op_apply) == "OperatorLinear: matrix-free apply! only"
    @test_throws ArgumentError step!([1.0], TimeStepper(SemilinearProblem(z!, op_apply), [1.0]; method = IMEXEuler()), 0.1)
    skew_p = SemilinearProblem(z!, MatrixLinear([0.0 1.0; -1.0 0.0]); energy = u -> sum(abs2, u))
    u_skew = [1.0, 0.0]
    step!(u_skew, TimeStepper(skew_p, u_skew; method = Relaxation(SSPRK33())), 0.1)
    @test abs(sum(abs2, u_skew) - 1.0) < 1e-14
    @test_throws ArgumentError SymmetricComposition(TaylorMethod(), [1]; order = 2)
    @test_throws ArgumentError LaguerreStep(true; gamma = true)
    @test abs(TaylorJet([2.0, 1.0])).coeffs == [2.0, 1.0]
    @test abs(TaylorJet([-2.0, 1.0])).coeffs == [2.0, -1.0]
    @test_throws DomainError abs(TaylorJet([0.0, 1.0]))
    @test_throws ArgumentError paraexp!(ComplexF64[1], SemilinearProblem((r, u, t) -> (r .= imag.(u)), DiagonalLinear(im)),
                                        1.0, ParaExp(ETDRK4(); slices = 2, substeps = 2))
    @test_throws ArgumentError paraexp!([1.0], SemilinearProblem((r, u, t) -> (r .= 1 .+ sinpi(4t) .* u), DiagonalLinear(0.0)),
                                        1.0, ParaExp(ETDRK4(); slices = 2, substeps = 2))
end

end
