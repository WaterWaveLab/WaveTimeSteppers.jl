# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Cover
using WaveTimeSteppers, LinearAlgebra

function breather()
    K = 31
    κ = sqrt(2.0)
    M = 4(K + 1)
    x = (2π / (κ * M)) .* (-M÷2:M÷2-1)
    k = κ .* (-K:K)
    F = cis.(x * k')
    c = cos.(κ .* x) .* (sech(5.0) / κ)
    ψ = cis(-5.0) .* (c .- im * tanh(5.0)) ./ (1 .- c)
    u = (F' * ψ) / M

    wave = SemilinearProblem(DiagonalLinear(-im .* k.^2 ./ 2)) do rate, u, t
        mul!(ψ, F, u)
        @. ψ = im * abs2(ψ) * ψ
        mul!(rate, F', ψ, 1/M, 0)
    end
    times = -5:0.05:5
    run = evolve!(u, wave, (-5, 5); rtol = 1e-10, saveat = times)
    field = F * hcat(run.samples...)
    return (; x, times, field)
end

train = breather()
Main.record("breather", "x,t,modulus") do row
    for (j, t) in pairs(train.times), (i, x) in pairs(train.x)
        row(x, t, abs(train.field[i,j]))
    end
end

# The classical method on the grid of the first program, with a few steps less than its limit of stability asks for and
# with enough of them, and the same on a grid twice as fine.
function classical(n, steps)
    κ = sqrt(2.0)
    x = (0:n-1) .* (2π / (κ * n))
    k = κ .* [0:n÷2-1; -n÷2:-1]
    F = cis.(x * k')
    c = cos.(κ .* x) ./ κ
    exact(t) = @. cis(t) * (c + im * sinh(t)) / (c - cosh(t))
    ψ = exact(-5.0)
    u = (F' * ψ) / n
    wave = SemilinearProblem(DiagonalLinear(-im .* k.^2 ./ 2)) do rate, u, t
        mul!(ψ, F, u)
        @. ψ = im * abs2(ψ) * ψ
        mul!(rate, F', ψ, 1/n, 0)
    end
    worst = Ref(0.0)
    look(u, t) = (worst[] = max(worst[], maximum(abs, F * u - exact(t))))
    run = evolve!(u, wave, (-5, 5); method = ClassicalRK4(), step = 10 / steps, observe = look)
    return maximum(abs2, k) / 2, run.evaluations, worst[]
end
Main.record("classical", "points,steps,frequency,calls,error") do row
    for (n, steps) in ((64, 3600), (64, 3622), (128, 14400), (128, 14483))
        row(n, steps, classical(n, steps)...)
    end
end
end
