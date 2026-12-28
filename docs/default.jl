# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers

function chosen(problem)
    run = evolve!([1.0], problem, 0.0)
    @assert TimeStepper(problem, [1.0]).method == run.stepper.method
    run.stepper.method
end

decay!(rate, u, t) = fill!(rate, 0)
println("# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
println(GeneralizedLawson())
linear = chosen(SemilinearProblem(decay!, DiagonalLinear([-1.0])))
plain = chosen(SemilinearProblem(decay!))
@assert linear == chosen(SemilinearProblem(decay!, DiagonalLinear(0.0))) == ETDRK43()
@assert plain == LawsonDP54()
println(linear)
println(plain)
run = evolve!([1.0], SemilinearProblem(decay!), 1.0)
println(run.restart.steps.rtol)

include("measure/train.jl")
println(κ)
println(abs(Train(65).start[2]))
