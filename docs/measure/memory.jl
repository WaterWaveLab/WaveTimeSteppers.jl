# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module RunMemory
using WaveTimeSteppers

# Retained storage for one diagonal field, including the state, stepper and
# restart. Take the difference between two sizes to remove fixed overhead.
function measure(method, n, settings)
    calls = Ref(0)
    wave = SemilinearProblem(DiagonalLinear(-im .* collect(1.0:n))) do rate, u, t
        calls[] += 1
        fill!(rate, 0)
    end
    u = ones(ComplexF64, n)
    run = evolve!(u, wave, 1.0; method, settings...)
    @assert run.accepted == 8 && run.rejected == 0 && isempty(run.samples)
    Base.summarysize((u,run)), calls[]
end

Main.record("memory","method,steps,modes,bytes,calls") do row
    for method in (ETDRK43(), Krogstad43(), ETDRK54(), ETDRK54FSAL(), ETDHeun21(), LawsonDP54())
        for (mode,settings) in (("adaptive",(;first_step=1/8, max_step=1/8)), ("equal",(;step=1/8)))
            for n in (1024,2048)
                row(method, mode, n, measure(method,n,settings)...)
            end
        end
    end
end
end
