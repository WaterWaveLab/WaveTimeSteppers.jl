# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Current
using WaveTimeSteppers, FFTW, LinearAlgebra
FFTW.set_num_threads(1)

# The viscous bore u_t + u u_x = ν u_xx. Retain modes 0 through (n − 1)/2.
const n, ν = 577, 0.05
const x = range(0, 2π, length=n+1)[1:n]
const k = collect(0.0:n÷2)
const M = nextprod((2,3,5), 3(n÷2)+1)
const padded = zeros(ComplexF64, M÷2+1)
const hat, field = similar(padded), zeros(M)
const forward, inverse = plan_rfft(field), plan_irfft(copy(padded), M)

function exact(t, U)
    b = 0.99exp(-ν*t)
    values = [U + 2ν*b*sin(y-U*t)/(1+b*cos(y-U*t)) for y in x]
    rfft(values)[1:length(k)] ./ n
end

function cost(U, inside, method)
    calls = Ref(0)
    L = inside ? -ν .* k.^2 .- im .* U .* k : complex.(-ν .* k.^2)
    wave = SemilinearProblem(DiagonalLinear(L)) do rate, u, t
        calls[] += 1
        fill!(padded, 0)
        padded[1:length(k)] .= u .* M
        mul!(field, inverse, padded)
        field .= field .^ 2
        mul!(hat, forward, field)
        rate .= -0.5im .* k .* view(hat,1:length(k)) ./ M
        inside && (rate .+= im .* U .* k .* u)
    end
    reference = exact(5.0,U)
    scale = norm(reference .- (k .== 0) .* U)
    # The current must not enlarge the absolute tolerance: measure the size without the mean.
    size = maximum(abs, view(exact(0.0,U), 2:length(k)))
    # The first tolerance in the prescribed sequence to meet the target.
    for j in 24:120
        calls[] = 0
        u = exact(0.0,U)
        rtol = 10.0^(-j/12)
        evolve!(u, wave, 5.0; method, rtol, atol = rtol * size / 100)
        err = norm(u .- reference)/scale
        err < 1e-6 && return (calls[],rtol,err)
    end
    error("No tolerance met the bore error target for $method at U=$U. Check the grid and tolerance range.")
end

Main.record("current","method,location,calls,rtol,error") do row
    for (name,method) in (("LawsonDP54", LawsonDP54()),
                          ("GeneralizedLawson (1)", GeneralizedLawson(LawsonDP54(),1)),
                          ("ETDRK43", ETDRK43()))
        for (where,U,inside) in (("none",0.0,false),("N",1.0,false),("L",1.0,true))
            row(name,where,cost(U,inside,method)...)
        end
    end
end
end
