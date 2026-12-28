# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Disturbances of the travelling train of the Korteweg–de Vries equation u_t + 6 u u_x + u_xxx = 0 under one step of a method.
# In the frame of the train the step map does not depend on time, and its eigenvalues tell whether a disturbance grows.
using WaveTimeSteppers, FFTW, LinearAlgebra
FFTW.set_num_threads(1); BLAS.set_num_threads(1)

arithmetic_geometric(a, g) = (while abs(a - g) > 4eps(a); a, g = (a + g)/2, sqrt(a*g); end; a)
const QUARTER = π / 2 / arithmetic_geometric(1.0, sqrt(0.5))          # the complete elliptic integral K(m = 1/2)
const κ = π / QUARTER                                                 # the smallest wavenumber, the period is 2K
function sn(x, m = 0.5)                                               # descending Landen transformation of the amplitude
    a, c, g = [1.0], [sqrt(m)], sqrt(1 - m)
    while c[end] > 1e-16
        push!(c, (a[end] - g)/2); next = (a[end] + g)/2; g = sqrt(a[end]*g); push!(a, next)
    end
    φ = 2.0^(length(a) - 1) * a[end] * x
    for i in length(a):-1:2; φ = (φ + asin(c[i]/a[i] * sin(φ)))/2; end
    return sin(φ)
end

struct Train; k; problem; start; end
function Train(n)
    x = (0:n-1) .* (2QUARTER/n); m = (n - 1) ÷ 2; k = κ .* (0:m)
    M = nextprod((2, 3, 5), 3n ÷ 2 + 1); big = zeros(ComplexF64, M ÷ 2 + 1); phys = zeros(M); hat = similar(big)
    forward, inverse = plan_rfft(phys), plan_irfft(copy(big), M)
    problem = SemilinearProblem(DiagonalLinear(im .* k .^ 3)) do rate, u, t
        fill!(big, 0); big[1:m+1] .= u .* M; mul!(phys, inverse, big); phys .= phys .^ 2; mul!(hat, forward, phys)
        rate .= -3im .* k .* view(hat, 1:m+1) ./ M
    end
    return Train(k, problem, rfft([1/6 + 1 - sn(y)^2 for y in x])[1:m+1] ./ n)
end

"The rate of growth of the fastest growing disturbance, from the matrix of one step of length h."
function growth(train, method, h; δ = 1e-6)
    m = length(train.k) - 1; mean = real(train.start[1]); back = cis.(train.k .* h); scale = sqrt.(vcat(train.k[2:end], train.k[2:end]))
    reals(u) = vcat(real.(u[2:end]), imag.(u[2:end])); state(v) = vcat(complex(mean), complex.(v[1:m], v[m+1:2m]))
    # This equation is autonomous. Each perturbation replaces the state, so
    # the stepper forgets its last rate but can reuse the functions of hL.
    stepper = TimeStepper(train.problem, train.start; method)
    advance(v) = (u = state(v); step!(u, stepper, h); reals(u .* back))
    v₀, J = reals(train.start), zeros(2m, 2m)
    for j in 1:2m
        e = zeros(2m); e[j] = δ * scale[j]
        J[:, j] = (advance(v₀ .+ e) .- advance(v₀ .- e)) ./ (2e[j])
    end
    return log(maximum(abs, eigvals(Diagonal(1 ./ scale) * J * Diagonal(scale)))) / h
end

"D(θ) = |Σ b_i exp(iθc_i)|² − 2 Re Σ b_i a_il exp(iθ(c_i − c_l)) for the Runge–Kutta table of a Lawson method."
function symbol(method, θ)
    t = WaveTimeSteppers.table(Float64, method); s = length(t.b)
    S = sum(t.b[i] * cis(θ * t.c[i]) for i in 1:s)
    T = sum(t.b[i] * t.rows[i][l] * cis(θ * (t.c[i] - t.c[l])) for i in 1:s for l in eachindex(t.rows[i]); init = 0.0im)
    return abs2(S) - 2real(T)
end

"The rate of growth from the formula: (h/2) Σ 36 k_j k_l U₁² D(h(Ω_l − Ω_j)) over the neighbours l of the harmonic j, Ω(k) = k³ + k."
function formula_rate(train, method, h)
    k, U₁ = train.k, abs(train.start[2]); Ω = k .^ 3 .+ k; m = length(k)
    share(j, l) = 1 < l <= m ? 36k[j] * k[l] * U₁^2 * symbol(method, h * (Ω[l] - Ω[j])) : 0.0
    return maximum(h/2 * (share(j, j - 1) + share(j, j + 1)) for j in 2:m)
end

"Evaluations of N over the duration T with the largest step for which no disturbance grows by more than a factor e."
function predicted_cost(method, n, evaluations; T = 5.0)
    train = Train(n); slow(h) = formula_rate(train, method, h) < 1/T
    above = 0.02 / (3κ * train.k[end]^2)
    while slow(above); above *= 1.002; end
    below = above / 1.002                                                 # the limit lies between the two steps
    for _ in 1:40; h = (below + above)/2; slow(h) ? (below = h) : (above = h); end
    return round(Int, evaluations * T / below)
end

