<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Choosing a method with the phase ratio

Measure the phase ratio mid-run to choose among Lawson, generalized Lawson and exponential time steppers, catch stiff-balance and rest-state traps, and verify fifth-order exponential accuracy.

## The decision and hand prediction

Given a semilinear wave equation `du/dt = L u + N(u, t)` whose linear operator `L` is integrated exactly ([Hochbruck2010](@cite)), you must choose between [`LawsonDP54`](@ref) ([Lawson1967](@cite); [Dormand1980](@cite)), the default [`ETDRK43`](@ref) (built on [Cox2002](@cite)), [`GeneralizedLawson`](@ref)`(LawsonDP54(), 1)` ([Krogstad2005](@cite)) and the fifth-order exponential pair [`ETDRK54`](@ref) ([Butcher1964](@cite); [Celledoni2008](@cite)). Picking the wrong family can cost more than ten times as many evaluations of `N` at the same accuracy, or even break down completely at large equal steps under strong damping.

Every time step has to follow the phase between each free mode and the force `N` acting on it. The diagnostic [`phase_ratio`](@ref) computes `R = |N′ − L N| / |N′|` along the motion: values with `R < 1` mean that the force turns with the free waves so a Lawson method has almost nothing left to integrate, whereas values with `R ⩾ 1` mean that the force changes more slowly than the linear rate so exponential or past-fitted generalized Lawson methods take much longer steps. All five steps below share one Julia session and depend only on `WaveTimeSteppers` and the standard library `Printf` (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_phase.jl`). See [split](@manual), [angles](@manual) and [ratio](@manual) for the derivation of `R`.

## Step 1: Hand prediction and resonant triad baseline

Consider a resonant three-wave triad with linear frequencies `ω = [1, 2, 3]` (`ω₃ = ω₁ + ω₂`), linear operator [`DiagonalLinear`](@ref)`(-im .* ω)`, quadratic coupling `N₁ = −i a₂* a₃`, `N₂ = −i a₁* a₃` and `N₃ = −i a₁ a₂`, and initial amplitudes `[0.4, 0.3, 0.0]`. Because the three linear frequencies satisfy exact resonance, each quadratic product carries the same linear phase as the wave it drives, leaving only the slow envelope modulation in `N′ − L N` (as analysed for resonant three-wave interactions by [Yang2021c](@cite), Eq. (27)). Hand analysis therefore predicts `R < 1` mid-run and exact conservation of the two Manley–Rowe invariants `I₁ = |a₁|² + |a₃|² = 0.16` and `I₂ = |a₂|² + |a₃|² = 0.09`. Running [`evolve!`](@ref) with default [`ETDRK43`](@ref) to `t = 20` and sampling `run.samples` at `t = 10` confirms `R(10) = 0.1617 < 1` and invariant drift near `5 × 10⁻¹¹`. See [lawson-methods](@manual) for why resonant forces favour Lawson schemes.

[tut_phase-1](@example)

[The third mode gains exactly what each of the first two loses in squared amplitude. The two sums therefore stay constant even during the fastest exchange.](@drawing:triad_actions)

## Step 2: Confront free waves against a bound stiff-frequency mode

Compare all four methods at tight tolerance `rtol = 1e-9` against independent tight-tolerance references, reading cost from `run.evaluations` in the returned [`Evolution`](@ref). On the resonant triad (`R = 0.16`), [`LawsonDP54`](@ref) reaches relative error `1.03 × 10⁻⁹` in `950` evaluations, over eleven times fewer than the `10 526` evaluations of [`ETDRK43`](@ref) and nearly nine times fewer than the `8366` evaluations of [`ETDRK54`](@ref). Now reverse the regime with a bound stiff-frequency mode `u′ = (−100 − 100i) u + exp(−it) + 0.1 |u|² u` starting on its slow balance `u(0) = 1 / (100 + 99i)` over `0 ⩽ t ⩽ 5`. Hand arithmetic predicts `R ≈ |(−i) − (−100 − 100i)| / 1 = √(100² + 99²) ≈ 140.7 ≫ 1`, which [`phase_ratio`](@ref) confirms mid-run. Here the ranking flips cleanly: [`ETDRK54`](@ref) needs only `3053` evaluations for relative error `4.29 × 10⁻¹³`, beating [`ETDRK43`](@ref) (`3861` evaluations, error `2.95 × 10⁻¹⁰`), [`GeneralizedLawson`](@ref)`(LawsonDP54(), 1)` (`6008` evaluations, error `1.13 × 10⁻¹⁰`) and plain [`LawsonDP54`](@ref) (`34 304` evaluations, more than eleven times costlier than [`ETDRK54`](@ref)). See [exponential-methods](@manual) and [exponential-fifth](@manual) for the fourth- and fifth-order exponential constructions.

[tut_phase-2](@example)

[Left: final relative error against evaluations of N on the bound stiff-frequency mode with phase ratio 140.7 across tolerances from 10⁻³ to 10⁻¹⁰, showing ETDRK54 ahead of ETDRK43, GeneralizedLawson(LawsonDP54(), 1) and LawsonDP54. Right: error at time one against equal step h on the stiff balance equation u′ = −1000 (u − cos t) − sin t, contrasting the breakdown of LawsonRK4 against ETDRK4, ETDRK54 and GeneralizedLawson(LawsonDP54(), 1), with the dotted line marking h = 0.05.](@drawing:tut_phase)

## Step 3: Break two naive assumptions on stiff and rest-state modes

Two realistic shortcuts fail sharply. First, take the stiff balance equation `u′ = −1000 (u − cos t) − sin t` from `u(0) = 1`, whose exact solution `u(t) = cos t` varies slowly while `L = −1000` decays in `10⁻³` time units (a model of the stiff regime analysed by [Hochbruck2005](@cite)). At equal step `h = 0.05`, the dimensionless damping `|h λ| = 50` kills `exp(−50)` and `exp(−25)` in [`LawsonRK4`](@ref), leaving only its unattenuated final weight `1/6`, so the numerical endpoint collapses toward `(h/6)(1000 cos 1 − sin 1) ≈ 4.496` with error `3.955` against `cos 1 ≈ 0.540`. Second, calling [`phase_ratio`](@ref) at `t = 0` on a driven mode `u′ = −5i u + cos t` traps two mistakes: an exact zero rest state `[0.0 + 0.0im]` raises an `ArgumentError`, and a small perturbation `[1e-3 + 0.0im]` at `t = 0` yields `R(0) = Inf` because `N′(0) = −sin 0 = 0`, whereas the evolved mid-run state at `t = 1` returns the true finite value `R(1) = √(1 + 25 cot² 1) = 3.363`. See [stiff](@manual) and [calls-section](@manual).

[tut_phase-3](@example)

## Step 4: Recover stiff balance cleanly and verify fifth-order convergence

Solve the exact same stiff balance at `h = 0.05` with [`ETDRK54`](@ref) and [`GeneralizedLawson`](@ref)`(LawsonDP54(), 1)`. Exponential integration evaluates the `φ` functions analytically ([Hochbruck2010](@cite); [Kassam2005](@cite)) and reduces the error by nine orders of magnitude to `4.54 × 10⁻¹⁰`, while fitting a linear past polynomial in [`GeneralizedLawson`](@ref)`(LawsonDP54(), 1)` ([Krogstad2005](@cite), Eqs. (58) and (59)) cuts the error almost five-hundredfold to `8.02 × 10⁻³` (and drops rapidly as `h` shrinks, as seen in the right panel above). Finally, integrate the nonlinear forced mode `u′ = 3i u + u² cos t` from `u(0) = 1` over `0 ⩽ t ⩽ 2` with equal steps `h = 0.05` and `h = 0.025` against its closed-form solution to confirm that [`ETDRK54`](@ref) converges at measured order `p = 5.01`. See [past](@manual), [exponential-fifth](@manual) and [accuracy](@manual).

[tut_phase-4](@example)

## Step 5: Boundary checks and real-problem checklist

Verify two edge cases that often surprise first-time users and automated workflows. A free wave with identically zero force (`N = 0`) returns `phase_ratio == 0.0`, signalling that any Lawson method is exact. Inspecting `run.restart.method` when `method` is omitted confirms that [`NoLinear`](@ref) defaults to [`LawsonDP54`](@ref), whereas [`DiagonalLinear`](@ref)`([0.0])` still counts as a linear part and defaults to [`ETDRK43`](@ref). Before choosing a solver for a production PDE or field simulation, follow four checks: measure [`phase_ratio`](@ref) on a mid-run state in `Float64` rather than at `t = 0` from rest or in `Float32`; when `R ⩾ 1`, test whether the problem is of Korteweg–de Vries type ([Korteweg1895](@cite): a spatial derivative in `N`, dispersion growing at least like `k²`, and no strong short-wave damping), as detailed on [Choose a method](choose.md); place every linear damping term and uniform current into `L` rather than `N`; and rank candidate methods by `run.evaluations` at equal final error against a tight-tolerance reference on a short trial window rather than at equal `rtol`. See [choice](@manual) and [advice](@manual) for the complete decision table, and download the figure data in [Phase-ratio benchmark CSV](@data:tut_phase).

[tut_phase-5](@example)

Try the same decision on the breather of [Akhmediev1986](@cite) from [the opening example](index.md). Measure the phase ratio both as the crest grows and near its peak. Count force evaluations at equal error in the complex envelope, since taking the modulus discards the phase.

[The breather grows from a small ripple, peaks at the centre and subsides. Shading measures the departure of the envelope modulus from the unit background. Matching the peak alone leaves the phase untested.](@animation:breather_focus)
