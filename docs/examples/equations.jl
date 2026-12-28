# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers, FFTW, Printf

function check_modes(name, exact, period, n, linear, factor, p, growth=0)
    x = period .* ((0:n-1) ./ n .- 0.5)
    j = fftfreq(n, n)
    keep = (p + 1) .* abs.(j) .< n
    k = (2π / period) .* j
    modes(v) = keep .* fft(v) ./ n
    start = exact.(x, 0.0)
    realwave = eltype(start) <: Real
    weight = factor.(k)
    problem = SemilinearProblem(DiagonalLinear(linear.(k))) do rate, u, t
        v = bfft(u)
        z = realwave ? real.(v) .^ p : abs2.(v) .^ (p ÷ 2) .* v
        rate .= weight .* modes(z) .+ growth .* u
    end
    u = modes(start)
    evolve!(u, problem, 0.25; method=LawsonRK4(), step=1/512)
    err = maximum(abs, bfft(u) .- exact.(x, 0.25))
    @printf("%-18s maximum error  %.2e\n", name, err)
end

check_modes("Modified KdV", (x,t) -> 0.65sech(0.65(x - 0.65^2*t)),
            80, 512, k -> im*k^3, k -> -2im*k, 3)
check_modes("Benjamin–Ono", (x,t) -> 12/(13 - 5cos(x - 13t/12)),
            2π, 64, k -> im*k*abs(k), k -> -im*k, 2)
check_modes("Kawahara", (x,t) -> 175/169*sech(sqrt(5/26)*(x - 360t/169))^4,
            80, 512, k -> im*(k^3 + k^5/10), k -> -3im*k, 2)
check_modes("Long waves", (x,t) -> 3sech((x - 2t)/sqrt(8))^2,
            80, 512, k -> -im*k/(1+k^2), k -> -im*k/(2+2k^2), 2)
##
check_modes("Derivative NLS", (x,t) -> 0.5cis(2x - 4.5t),
            2π, 64, k -> -im*k^2, k -> -im*k, 3)
check_modes("Quintic NLS", (x,t) -> 0.5cis(2x - (2 - 1/16)*t),
            2π, 64, k -> -im*k^2/2, k -> im, 5)
check_modes("Ginzburg–Landau", (x,t) -> sqrt(11/40)*cis(3x - 6.3275t),
            2π, 64, k -> -(0.01+0.015im)*k^2 - 2im*k,
            k -> -0.4-0.7im, 3, 0.2)
check_modes("Allen–Cahn", (x,t) -> 1/sqrt(1 + 3exp(-2t)),
            2π, 64, k -> -0.15k^2, k -> -1.0, 3, 1)
##
let n = 64
    x, k = (2π/n) .* (0:n-1), fftfreq(n, n)
    modes(v) = (4 .* abs.(k) .< n) .* fft(v) ./ n
    a = 1 .+ k .^ 2
    problem = SemilinearProblem(PairLinear(0, -a, 1, 0)) do rate, u, t
        rate[1] .= .-modes(real.(bfft(u[2])) .^ 3)
        fill!(rate[2], 0)
    end
    function total((v, q))
        sum(abs2, v)/2 + sum(a .* abs2.(q))/2 +
            sum(real.(bfft(q)) .^ 4)/(4n)
    end
    u = (modes(0.17sin.(x)), modes(0.45cos.(x) .+ 0.15sin.(2x)))
    initial = total(u)
    evolve!(u, problem, 0.25; method=LawsonRK4(), step=1/64)
    @printf("Klein–Gordon   absolute energy drift  %.2e\n",
            abs(total(u) - initial))
end
