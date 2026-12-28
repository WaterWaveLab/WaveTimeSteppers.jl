# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Damped
using WaveTimeSteppers, FFTW

# Hochbruck and Ostermann (2005), (6.1). The centred second difference is exact on x(1−x).
# The sine transform of type I diagonalises it. Applying the transform twice multiplies by 2n.
function walls(n)
    x = (1:n-1) ./ n
    a = x .* (1 .- x)
    sine = FFTW.plan_r2r(a, FFTW.RODFT00)
    modes(v) = (sine * v) / (2n)
    λ = @. -4n^2 * sinpi(x/2)^2
    problem = SemilinearProblem(DiagonalLinear(λ)) do rate, u, t
        v = sine * u
        s = exp(t)
        @. v = (2 + a)*s + (inv(1 + v^2) - inv(1 + (a*s)^2))
        rate .= modes(v)
    end
    return problem, modes(a), u -> maximum(abs, sine * u - exp(1)*a)
end

# A periodic heat equation with the same reaction. Add the force y_t − y_xx − 1/(1+y²)
# for the travelling wave y = sin(8x − 12t). Fourier differentiation is exact on y.
function periodic(n)
    phase = (16π/n) .* (0:n-1)
    fourier = plan_rfft(phase)
    λ = -((0:n÷2) .^ 2.0)
    problem = SemilinearProblem(DiagonalLinear(λ)) do rate, u, t
        v = fourier \ u
        for i in eachindex(v)
            y, c = sincos(phase[i] - 12t)
            v[i] = -12c + 64y + (inv(1 + v[i]^2) - inv(1 + y^2))
        end
        rate .= fourier * v
    end
    return problem, fourier * sin.(phase), u -> maximum(abs, (fourier \ u) - sin.(phase .- 12))
end

function measure(row, name, (problem, initial, error))
    for method in (ETDRK4(), Krogstad4(), HochbruckOstermann4(), LawsonRK4(), LawsonDP54(),
                   GeneralizedLawson(LawsonDP54(), 1))
        for j in 3:10
            u = copy(initial)
            h = 2.0^(-j)
            run = evolve!(u, problem, 1; method, step=h)
            @assert run.accepted == 2^j
            row(name, repr(string(method)), h, error(u))
        end
    end
end
Main.record("damped", "problem,method,h,error") do row
    measure(row, "walls", walls(201))
    measure(row, "periodic", periodic(256))
end
end
