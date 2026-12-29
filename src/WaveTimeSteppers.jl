# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaveTimeSteppers

Advance in time the equation

    du/dt = L u + N(u, t),

where the linear part `L` acts on each wavenumber separately, by one number
([`DiagonalLinear`](@ref)) or by a 2 × 2 matrix on a pair of fields
([`PairLinear`](@ref)), and `N` is any function of the state and of time. The
linear part is integrated exactly, in all methods but `ClassicalRK4`, via integrating factors ([Lawson (1967)](@cite:Lawson1967)) or exponential integrators ([Hochbruck and Ostermann (2010)](@cite:Hochbruck2010)). Linear waves
therefore carry no error in time. The step has to follow the nonlinear terms
alone, with the phases of the waves that they bring together.

The names to begin with are [`SemilinearProblem`](@ref), which states the
equation, [`evolve!`](@ref), which advances a state over a duration, and
[`TimeStepper`](@ref) with [`step!`](@ref) for a loop of one's own.

# Which method

Without a `method`, [`evolve!`](@ref) uses [`LawsonDP54`](@ref) ([Lawson (1967)](@cite:Lawson1967); [Dormand and Prince (1980)](@cite:Dormand1980)) for a problem without a linear
part, and this choice can stay. With a linear part it uses [`ETDRK43`](@ref) (built on [Cox and Matthews (2002)](@cite:Cox2002)), a safe start
and seldom the cheapest choice. Two questions then lead to a better one.

Does the force turn with the waves? Take a typical state `u` of the run at its time `t`, not
the start, and compute `R = phase_ratio(u, problem, t)`, see [`phase_ratio`](@ref). This number
divides the speed at which the force changes for an observer who turns with each free wave by
its speed for one at rest. Below one the force turns with the waves. Is the
wave of Korteweg–de Vries type ([Korteweg and de Vries (1895)](@cite:Korteweg1895))? We call it so when the force contains a derivative, the
frequency grows at least like `k²`, and no strong damping acts on the short waves.

| Phase ratio | Wave | Method to try |
|:---|:---|:---|
| `R < 1` | any | `LawsonDP54()` |
| `R ⩾ 1` | not of KdV type | `GeneralizedLawson(LawsonDP54(), 1)`, for a slow force also with `2` in place of `1` |
| `R ⩾ 1` | of KdV type, a train nearly at rest on the grid | the default |
| `R ⩾ 1` | of KdV type, any other wave | the default or `LawsonDP54()` with `rtol = 1e-8`, the cheaper at the same error on a short part of the run |

Make the grid of a wave of KdV type as coarse as the wave allows before you try a Lawson method
on it. When the ratio crosses one during the run, try the methods of both cases.

The rule rests on forty waves. For a final relative error of 10⁻⁶ the method of the first
line needed 4 to 39 % of the evaluations of `N` that the default needed, and the method of the
second line 29 to 70 %. On a wave of KdV type a finer grid can make a Lawson method
costlier. On our disturbed wave train its cost grew like the square of the number of points,
while the default made the same calls on every grid.

On sixteen waves the default cost at most about 4.75 times as much as the cheapest method, for
the same error. The method [`Krogstad43`](@ref) (built on [Krogstad (2005)](@cite:Krogstad2005)) did as well, with 4.66 times, since a difference
below ten per cent decides nothing. A wave train followed over 552 periods decided. There
`Krogstad43()` took 1.08 to 4.70 times as many evaluations as `ETDRK43()`.

The method [`DingKang43`](@ref) ([Ding and Kang (2017)](@cite:Ding2017a)) uses the force at the end of a step again in the next one. This saves
one evaluation in each adaptive step, 11 to 26 % of the cost on these waves. Its
estimate of the error can be blind, that is, see almost nothing of a large error, even for a
force without explicit time dependence. Check it against another method before you rely on it.

Two fifth-order exponential pairs are available when higher accuracy is needed on bound or stiff
waves. The pair [`ETDRK54`](@ref) adds a seventh force evaluation at half the golden ratio for
its fourth-order estimate and sees every single turning force, at the price of seven evaluations
per adaptive step (six for equal steps) and more storage. The pair [`ETDRK54FSAL`](@ref) (whose classical limit belongs to [Balac (2013)](@cite:Balac2013a)) reuses
the force at the accepted endpoint so both adaptive and equal steps cost six evaluations, but its
estimate has exact blind spots where the linear angle `θ = |ωh|` satisfies `tan(θ/2) = θ/2` or
`θ = 8πm`, so check it against [`ETDRK54`](@ref) or [`ETDRK43`](@ref) before relying on it.

All methods can take equal steps, `step = h`, which a [`Relaxation`](@ref) then
makes a little shorter or longer. The methods with an error estimate
can also choose them from a tolerance. For a long deterministic run prefer a tolerance, since
equal steps can feed a tiny disturbance until the wave breaks up. The numbers of evaluations below are those
of one step, first with chosen and then with equal steps, once the run is under
way, for a deterministic run without relaxation or extra output. Choosing the first trial automatically costs one extra evaluation.
The check for explicit time dependence in `DingKang43()` also costs one evaluation per adaptive run.
The order 4(3) means a result of order four with a companion of order three, whose distance
from the result estimates the error.

| Method | Order | Chosen | Equal | Use |
|:---|---:|---:|---:|:---|
| [`ETDRK43`](@ref) | 4(3) | 5 | 4 | Default with a linear part |
| [`ETDRK54`](@ref) | 5(4) | 7 | 6 | Higher accuracy on bound or stiff waves, non-blind estimate |
| [`ETDRK54FSAL`](@ref) | 5(4) | 6 | 6 | Six-call fifth-order pair, with an estimate that has blind spots |
| [`DingKang43`](@ref) | 4(3) | 4 | 4 | Fewer evaluations, with an estimate that can be blind |
| [`Krogstad43`](@ref) | 4(3) | 5 | 4 | Strong damping under a rough forcing |
| [`LawsonDP54`](@ref), [`LawsonTsit54`](@ref) | 5(4) | 6 | 6 | Free waves, damped or not |
| [`LawsonCashKarp54`](@ref) | 5(4) | 6 | 6 | Free undamped waves |
| [`LawsonRK43`](@ref) | 4(3) | 5 | 4 | Free waves, moderate tolerances |
| [`LawsonBS32`](@ref) | 3(2) | 3 | 3 | Free waves, loose tolerances |
| [`LawsonVerner`](@ref)`(6)` | 6(5) | 8 | 7 | Free waves, tight tolerances |
| [`LawsonVerner`](@ref)`(7)`, `(8)`, `(9)` | 7(6), 8(7), 9(8) | 10, 13, 16 | 9, 12, 15 | Free undamped waves, tight tolerances |
| [`ETDHeun21`](@ref) | 2(1) | 2 | 2 | Damped modes under a slow forcing |
| [`LawsonRK4`](@ref) | 4 | | 4 | Free waves in equal steps |
| [`ETDRK4`](@ref), [`Krogstad4`](@ref) | 4 | | 4 | Bound or damped waves in equal steps |
| [`HochbruckOstermann4`](@ref) | 4 | | 5 | Strong damping under a rough forcing |
| [`LawsonAdamsBashforth`](@ref)`(3)`, `(4)` | 3, 4 | | 1 | Costly `N`, smooth waves |
| [`ClassicalRK4`](@ref) | 4 | | 4 | A check without exact linear part |

With [`LawsonRungeKutta`](@ref) an explicit Runge–Kutta formula of your own becomes a Lawson method.

Three more build on a Lawson Runge–Kutta method `m` and keep its order and its
evaluation count for deterministic steps. The methods [`GeneralizedLawson`](@ref)`(m, q)` ([Krogstad (2005)](@cite:Krogstad2005)) and [`ModifiedLawson`](@ref)`(m, q)` ([Eichwald (2013)](@cite:Eichwald2013))
integrate a polynomial fitted to `N` exactly. The method [`OptimizedLawson`](@ref)`(m)` ([Lovisetto et al. (2022)](@cite:Lovisetto2022))
moves the mean nonlinear frequency into the linear part. With any one-step method,
[`Relaxation`](@ref)`(m)` ([Ketcheson (2019)](@cite:Ketcheson2019); [Ranocha et al. (2020)](@cite:Ranocha2020)) conserves the energy of the problem by adjusting the step
and may need extra evaluations. Random forcing ([Jentzen and Kloeden (2009)](@cite:Jentzen2009)) requires equal forward steps
with a one-step method without relaxation. Each kick invalidates the saved rate. Keep the
default there and repeat the run with half the step.

# Example

Three waves whose wavenumbers satisfy `k₃ = k₁ + k₂` exchange energy, while
`|a₁|² + |a₃|²` and `|a₂|² + |a₃|²` stay constant (Manley and Rowe).

```jldoctest
julia> using WaveTimeSteppers

julia> ω = [1.0, 2.0, 3.0];

julia> triad = SemilinearProblem(DiagonalLinear(-im .* ω)) do rate, a, t
           rate[1] = -im * conj(a[2]) * a[3]
           rate[2] = -im * conj(a[1]) * a[3]
           rate[3] = -im * a[1] * a[2]
       end;

julia> a = [0.4 + 0.0im, 0.3 + 0.0im, 0.0 + 0.0im];

julia> before = (abs2(a[1]) + abs2(a[3]), abs2(a[2]) + abs2(a[3]));

julia> run = evolve!(a, triad, 20.0; rtol = 1e-10);

julia> after = (abs2(a[1]) + abs2(a[3]), abs2(a[2]) + abs2(a[3]));

julia> all(isapprox.(before, after; rtol = 1e-8))
true
```
"""
module WaveTimeSteppers

using LinearAlgebra: I, SymTridiagonal, dot, eigen, issuccess, ldiv!, lu, mul!, norm
using Random: AbstractRNG, default_rng, randn!
import WaterWaveBase: energy, evolve!, step!

export AbstractTimeProblem, SemilinearProblem, DiagonalLinear, PairLinear, MatrixLinear, OperatorLinear, NoLinear, WhiteNoise
export evolve!, step!, adaptive_step!, interpolate!
export TimeStepper, Evolution, EvolutionRestart, components, current_time
export LawsonRK4, LawsonRK43, LawsonBS32, LawsonCashKarp54, LawsonDP54, LawsonTsit54
export LawsonVerner, LawsonRungeKutta, LawsonAdamsBashforth, ClassicalRK4
export ModifiedLawson, GeneralizedLawson, OptimizedLawson
export ETDHeun21, ETDRK4, ETDRK43, DingKang43, Krogstad4, Krogstad43, HochbruckOstermann4, ETDRK54, ETDRK54FSAL
export Relaxation, SteadyController, ElementaryController, PIController, H211b, H211PI
export TimeMethod, phi, phase_ratio, method_order, has_error_estimate
export SSPMethod, SSPRK22, SSPRK33, SSPRK43, SSPRK104, ImplicitMidpoint
export IMEXMethod, IMEXEuler, IMEXARS222, IMEXARS232, IMEXARS233, IMEXARS343, IMEXARS443, IMEXCNAB, IMEXSBDF

include("states.jl")
include("quadrature.jl")
include("phi.jl")
include("linear.jl")
include("noise.jl")
include("problem.jl")
include("tableaux.jl")
include("lawson.jl")
include("exponential.jl")
include("adams.jl")
include("controllers.jl")
include("clock.jl")
include("stepper.jl")
include("ratio.jl")
include("relaxation.jl")
include("evolve.jl")
include("show.jl")
include("ssp.jl")
include("implicit.jl")
include("imex.jl")
include("symplectic.jl")
include("multisymplectic.jl")
include("energy_stable.jl")
include("lie_utils.jl")
include("lie_group.jl")
include("stiefel.jl")
include("sdc.jl")
include("taylor.jl")
include("laguerre.jl")
include("parallel_time.jl")

end
