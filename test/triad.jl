# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The waves and the lists of methods that the groups stepping, restarts and relaxation share.

# Three resonant waves (Manley and Rowe), with the energy Re(a₁ a₂ ā₃) + Σ ω|a|²/2 up to a factor.
const ω = [1.0, 2.0, 3.5]
function triad!(rate, a, t)
    rate[1] = -im * conj(a[2]) * a[3]
    rate[2] = -im * conj(a[1]) * a[3]
    rate[3] = -im * a[1] * a[2]
end
triad_energy(a) = sum(ω .* abs2.(a)) + 2real(a[1] * a[2] * conj(a[3]))
const TRIAD = SemilinearProblem(triad!, DiagonalLinear(-im .* ω); energy = triad_energy)
const START = ComplexF64[0.4, 0.3im, 0.1]
const PAIRS = [LawsonRK43(), LawsonBS32(), LawsonCashKarp54(), LawsonDP54(), LawsonTsit54(), LawsonVerner.(6:9)..., ETDHeun21(), ETDRK43(), DingKang43(), Krogstad43(), ETDRK54(), ETDRK54FSAL(),
               ModifiedLawson.(Ref(LawsonDP54()), 0:2)..., GeneralizedLawson.(Ref(LawsonDP54()), 1:2)..., OptimizedLawson(LawsonDP54())]
const EQUAL = [ClassicalRK4(), LawsonRK4(), LawsonAdamsBashforth(3), LawsonAdamsBashforth(4), ETDRK4(), Krogstad4(), HochbruckOstermann4()]
solution(T) = (u = copy(START); evolve!(u, TRIAD, T; method = LawsonVerner(8), rtol = 1e-14); u)
const END = solution(10.0)
gap(u, v = END) = maximum(abs, u .- v)
