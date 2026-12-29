<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose a method

This page leads from a wave to a call. It tells which method was the fastest on similar waves, counted in calls to `N`, and what the call will cost. The formulas and the coefficients of all methods stand on [a page of their own](formulas.md).

## Which method fits the wave?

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

The rule rests on forty waves. For a final relative error of [target](@number) the method of the first
line needed [lowShare](@number) of the evaluations of `N` that the default needed, and the method of the
second line [otherShare](@number). On a wave of KdV type a finer grid can make a Lawson method
costlier. On our disturbed wave train its cost grew like the square of the number of points,
while the default made the same calls on every grid.

On sixteen waves the default cost at most about [etdRisk](@number) times as much as the cheapest method, for
the same error. The method [`Krogstad43`](@ref) (built on [Krogstad (2005)](@cite:Krogstad2005)) did as well, with [krogstadRisk](@number) times, since a difference
below ten per cent decides nothing. A wave train followed over [pairPeriods](@number) periods decided. There
`Krogstad43()` took [pairRange](@number) times as many evaluations as `ETDRK43()`.

The method [`DingKang43`](@ref) ([Ding and Kang (2017)](@cite:Ding2017a)) uses the force at the end of a step again in the next one. This saves
one evaluation in each adaptive step, [savedShare](@number) of the cost on these waves. Its
estimate of the error can be blind, that is, see almost nothing of a large error, even for a
force without explicit time dependence. Check it against another method before you rely on it.

Two fifth-order exponential pairs are available when higher accuracy is needed on bound or stiff
waves. The pair [`ETDRK54`](@ref) adds a seventh force evaluation at half the golden ratio for
its fourth-order estimate and sees every single turning force, at the price of seven evaluations
per adaptive step (six for equal steps) and more storage. The pair [`ETDRK54FSAL`](@ref) (whose classical limit belongs to [Balac (2013)](@cite:Balac2013a)) reuses
the force at the accepted endpoint so both adaptive and equal steps cost six evaluations, but its
estimate has exact blind spots where the linear angle `θ = |ωh|` satisfies `tan(θ/2) = θ/2` or
`θ = 8πm`, so check it against [`ETDRK54`](@ref) or [`ETDRK43`](@ref) before relying on it.

The table gives the calls to `N` for a final relative error of [target](@number) on sixteen waves, in the order of their phase ratio `R`, the median over ten moments of the run. Generalized (1) means `GeneralizedLawson(LawsonDP54(), 1)`. The method in the last column treats `L` like any other term. A dash means that it did not arrive.

[webSixteen](@table)

[Calls to N of GeneralizedLawson(LawsonDP54(), 1) divided by those of the default, against the phase ratio, for three final errors on 39 of the forty waves. Below the dotted line the Lawson method is cheaper. A vertical line leads to the result on a grid twice as fine, where it was measured and differs by more than 5 per cent. The train at rest has an infinite ratio and lies outside the frame.](@drawing:ratio)

## What still limits the step?

The linear part can be stiff. Integrating it exactly removes its own linear stability restriction, but rapid changes in `N` still matter. Advection left in `N` can impose a CFL condition. For example, doubling the largest wavenumber doubles the frequency of a constant transport term at that mode. Halve the step to keep the same phase advance. For rapid external forcing reduce `max_step`.

Write `method = LawsonDP54()` after the semicolon in `evolve!` to choose a method. Type `?WaveTimeSteppers` for the full list. Give `step = h` for equal steps of length `h` or slightly less to fit the duration. Methods without an estimator require this. For long deterministic runs prefer a tolerance. A disturbance can grow over [many periods](run.md#Long-runs) at a fixed step.

White noise makes the equation stochastic. Set `noise = WhiteNoise(σ)`, keep the default method, take equal steps forward (with exact linear transition covariances following [Jentzen2009](@cite) and second-order weak split kicks following [Talay1990](@cite) and [Leimkuhler2015](@cite)) and halve the step to check the statistics. See [forcing and noise](equation.md#Forcing-and-noise) for sampling and method restrictions.

## Do you need to preserve energy, phase space, or manifold geometry?

For a semilinear equation that conserves energy on the grid, give the problem `energy = u -> ...` and the run `method = Relaxation(LawsonDP54())`, which applies the relaxation method of [Ketcheson2019](@cite), [Ranocha2020](@cite) and [Ranocha2020a](@cite). Exclude linear growth, damping and noise. The steps can become a little shorter or longer. See [energy](equation.md#Nonlinear-terms-and-energy).

Preserving one energy does not imply that a method is symplectic ([Hairer2002](@cite)). When your equation carries geometric, stiff, or high-precision structure beyond periodic diagonal Fourier modes, choose one of the four companion families directly:

| Structure or goal | Page | Representative methods |
|:---|:---|:---|
| Sharp fronts, non-diagonal `L`, or stiff diffusion | [Sharp fronts, implicit midpoint and IMEX](imex-ssp.md) | `SSPRK33()`, `SSPRK104()`, `ImplicitMidpoint()`, `IMEXARS443()`, `IMEXSBDF(4)` |
| Hamiltonian waves, variational PDEs, or gradient flows | [Symplectic, multi-symplectic and energy-stable](geometric.md) | `StormerVerlet()`, `Yoshida4()`, `BlanesMoan6()`, `GaussLegendreRK(3)`, `PreissmannBox()`, `SAVCN()`, `RelaxedSAV()`, `IEQCN()`, `AverageVectorField()` |
| Matrix Lie groups, nonautonomous flows, or Stiefel frames | [Lie-group and Stiefel-frame methods](lie-group.md) | `RKMK4()`, `Magnus4()`, `Magnus6()`, `CommutatorFree4()`, `StiefelRKMK4()`, `StiefelCayley()` |
| Arbitrary order, stiff order preservation, or parallel time | [Deferred correction, Taylor, parallel time and Laguerre](high-order.md) | `SDC()`, `TaylorMethod()`, `Parareal`, `ParaExp`, `LaguerreStep(4)` |

For a separable Hamiltonian in `PartitionedProblem` or an exact subflow splitting in `SplitProblem` (including the split-step scheme of [Weideman1986](@cite) for cubic Schrödinger waves), `StormerVerlet()`, `Yoshida4()`, `Yoshida6()`, `BlanesMoan4()` and `BlanesMoan6()` preserve the canonical two-form explicitly. Non-separable Hamiltonians preserve the two-form with `GaussLegendreRK(s)` or `ImplicitMidpoint()`. See [symplectic-energy](@manual), [stiff-imex](@manual), [lie-group](@manual) and [high-order](@manual).

## Is your wave missing?

Compute its ratio. Then follow a short part of the run with the methods that the rule names, and compare their calls at the same error rather than at the same tolerance. The program does this for a wave of KdV type that changes its shape, a tall solitary wave that overtakes a low one. A run with a very small tolerance serves as the exact wave.

[trial](@example)

At equal tolerances the two methods make similar errors here. The default needs fewer calls with the tolerance 10⁻⁴, the Lawson method with the two smaller ones. On a grid twice as fine, `n = 257`, the default keeps its cost and the Lawson method loses its advantage.

## What does a method charge for?

An exponential method ([Hochbruck2010](@cite)) charges for accuracy, a Lawson method ([Lawson1967](@cite)) for the grid. The figure shows this on a disturbed KdV train ([Korteweg1895](@cite)). There each further digit costs the default about [oneDigitFourth](@number) times more calls, on every grid. The method `LawsonDP54()` ([Dormand1980](@cite)) gives further digits almost for nothing, but needs four times more calls when the number of points doubles.

[The sloping curves show ETDRK43 and the nearly vertical ones LawsonDP54. Circles, squares and diamonds mark 65, 129 and 257 points. The first harmonic of the train is disturbed by a tenth, and each of the next four by half as much as the one before.](@drawing:pays)

Keep the grid of a wave of KdV type as coarse as the wave allows before you run a Lawson method. On a finer grid you can instead set the empty harmonics to zero, in the start and in every rate. Then check on a short part of the run that the answer stays the same when you keep more of them. See [pays](@manual) for the measurements and [long](@manual) for the same train over many periods.

## Why this default?

The library cannot know your wave, so its default avoids the worst. The table divides the calls of a method by those of the cheapest method on each of the sixteen waves. The three error columns give geometric means, in which each of five families of waves counts the same. The column "Worst" gives the largest ratio at [target](@number), and "Time" the mean for the time of the computer.

[scores](@table)

Among the methods whose estimate of the error can be trusted, two have nearly the same worst ratio, `Krogstad43()` with [krogstadRisk](@number) and `ETDRK43()` with [etdRisk](@number). We count a difference below [margin](@number) as a tie. A long run decides between them. It follows the undisturbed train up to time [pairTime](@number), about [pairPeriods](@number) periods.

[pairs](@table)

At the same tolerance `Krogstad43()` needs [pairRange](@number) times as many calls as `ETDRK43()`. See [default](@manual) for the reasons.

## The option without a fifth call

The method `DingKang43()` advances the wave like the default ([Cox2002](@cite)) and compares its result with the endpoint-reusing companion of [Ding2017a](@cite), Table 4 (compare [Whalen2015](@cite), p. 584), which needs no call of its own. This saves one call in each adaptive step, [savedLeast](@number) to [savedMost](@number) per cent of the calls on the sixteen waves. In return the companion can be blind (see [Zoto2023](@cite) on robust exponential pairs).

It sees nothing of a force that depends on time alone. At the start of a run with a tolerance the library therefore refuses the pair when it finds that `N` changes with time at the same state. The companion sees little of a damping that turns with a fast wave. One wave with the damping `−0.01u` left in `N` ends with an error of [blindEnd](@number) per cent, the whole of the damping, against [blindInside](@number) per cent with the default. And it can miss the work of a free wave on its second harmonic. Two such modes, followed with the tolerance 10⁻⁹, end with an error of [drivenEnd](@number) per cent, against [drivenInside](@number) with the default.

Check this pair against another method before you rely on it. See [estimate](@manual).

## How many evaluations per step?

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

## Strong damping

Put linear damping in `L`, for example `λ = −γ − iω` in `DiagonalLinear` or a damping term in `PairLinear`. The default can miss fast damping left in `N`. On selected adaptive steps with more than one turn, `ETDRK43()` and `Krogstad43()` [warn once](estimate.md#When-the-warning-appears) if the estimated missed change exceeds twenty tolerances. Silence gives no guarantee. Equal steps give no warning. The pair of [Cash1990](@cite) (`LawsonCashKarp54()`) and the pairs of [Verner1978](@cite) from order seven (`LawsonVerner(7)` to `LawsonVerner(9)`) refuse linear decay in the direction of the step, whereas [Bogacki1989](@cite), [Dormand1980](@cite), [Tsitouras2011](@cite) and `LawsonVerner(6)` allow it.

Under strong damping the order of an exponential method can fall, as analysed by [Hochbruck2005](@cite), pp. 1086 to 1087 (who built `HochbruckOstermann4()` to preserve stiff order four; see also [Luan2014](@cite) on the fifth-order barrier). The table gives the factor by which the calls rise from a final error of [target](@number) to [tight](@number) on four damped waves. Order four alone would give [threeDigitsFourth](@number) and order five [threeDigitsFifth](@number).

[webStiff](@table)

## Bring a formula of your own

The function [`LawsonRungeKutta`](@ref) turns an explicit Runge–Kutta formula into a Lawson method ([Lawson1967](@cite)). Give its nodes, the rows of its coefficients without the empty first one, and its weights. With the weights of a companion the method can choose its steps from a tolerance. The library works out the orders of both formulas from these numbers using Butcher's rooted-tree conditions ([Hairer1993a](@cite), Theorem 2.13, p. 153). The program does this for the method of Heun, with that of Euler as its companion, and measures the order on a wave with a known solution.

[own](@example)

## Compare for yourself

The library WaterWaveBenchmarks holds the sixteen waves, two simpler ones and every run behind these tables. The call `wave_names()` lists the eighteen, `w = wave(:soliton)` makes one of them, and `table = compare(w, LawsonDP54(), ETDRK43())` follows it with the methods that you name. Read the calls for an error of 10⁻⁶ from `cost_at(table, 1e-6)`.

A solver of your own stands in the same table. Write it as a function `f(w, steps)` that returns the final state, and call `compare(w, "my solver" => f; settings = [100, 1000])`. The settings are its numbers of steps, so give the methods with a tolerance in a call of their own and join the two results with `[table; other]`. With `equal_steps(method)` a method of the library counts steps as well.

[Final error against the calls to N for five waves. Lines follow smaller tolerances or, for ClassicalRK4, smaller equal steps. The dotted line marks the error at which the costs are read.](@drawing:work)

The cost of an error is read where the curve passes it for good. At least two runs must meet the target after the last miss. A run that would need more than [budget](@number) calls, or [largeBudget](@number) for the disturbed train, is stopped and left out. See [costs-measured](@manual) for the details.

For many periods see [long runs](run.md#Long-runs), for a random force and a conserved energy [forcing and noise](equation.md#Forcing-and-noise) and [the energy](equation.md#Nonlinear-terms-and-energy).
