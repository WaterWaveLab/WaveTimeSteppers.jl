<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When a run goes wrong

First reproduce the problem on a small grid and check the start time, state and sign of the linear rates. Set the nonlinear rate to zero and compare one step with the exact linear motion.

## The error stays large

A local estimate can miss [a rapidly turning wave](estimate.md). Reduce `max_step` as well as `rtol` and compare at the same times. Repeat on a finer spatial grid. If doubling the resolution changes the answer, check the Fourier normalization and padding of products.

[Each slope uses the last two refinements of a smooth forced mode. A fine enough step reveals the order.](@drawing:orders)

## Damping causes trouble

For a problem with linear damping start with the default [shortDefault](@number) (built on [Cox2002](@cite)). Some methods have stages that go backwards and amplify damped modes. For a viscous front try `method = GeneralizedLawson(LawsonDP54(), 1)` ([Krogstad2005](@cite); [Dormand1980](@cite)). Under strong damping with rough forcing compare `method = Krogstad43()` or `HochbruckOstermann4()` ([Hochbruck2005](@cite), pp. 1086 to 1087). For equal steps the balance below illustrates `ETDRK4()`.

[For a mode tracking the cosine under strong damping, the error at time one depends on how the forcing is integrated. The gap marks zero measured error.](@drawing:balance)

## When the polynomial helps

When `GeneralizedLawson()` or `ModifiedLawson()` costs more than expected or its answer drifts, repeat the run with `method = LawsonDP54()` and with the default, and keep the cheapest that agrees with a smaller tolerance. The rest of this section tells when these two methods use their polynomial.

The method [`GeneralizedLawson`](@ref) ([Krogstad2005](@cite), Eqs. (58) and (59)) fits the present forcing and up to two past values at their accepted times. The method [`ModifiedLawson`](@ref) ([Eichwald2013](@cite), Chapter IV) takes derivatives from a cubic on the previous step. Both integrate the polynomial exactly with the linear part. If any of the three tests fails, the plain Lawson method ([Lawson1967](@cite)) advances that wave without the polynomial on the same step.

**Does the step resolve the wave?** Require `|Im(hλ)| + Re(hλ) ⩽ 1`. A pure rotation allows one radian. Damping permits a larger turn. An unresolved rotation can feed the free wave through a quadrature error. At ten radians the weights of `LawsonDP54()` miss [defect](@number) in the integral of `exp(10i(1 − s))` from zero to one.

**Does the wave answer its forcing?** Require `|λu + N| ⩽ |N|`. For nonzero `λ` the wave is then at least as close to `−N/λ` as rest is. When `Re(hλ) ⩽ −1` the free part dies quickly, so `Re((λu + N) N̄) ⩽ |N|²` suffices. This still excludes a forcing that reinforces the linear decay and could spuriously amplify the numerical wave.

**Is the forcing steady?** From the second step, let `N′` be the change in `N` over the previous accepted step divided by its length. Require `|hN′| ⩽ |N|` and `|N′| ⩽ |N′ − λN|`. A force that varies faster here than in the frame of the free wave is better left to plain Lawson. For `N = exp(−50t)` and `h = 0.1`, the first change is [slope](@number) times the remaining force, so the next step discards the polynomial.

Keep a fitted slope `p₁` only if `|hp₁| ⩽ |N|`, then a curvature `p₂` only if `|hp₂| ⩽ |p₁|`. For a pair both eigenvalues must pass the first test and both must decay fast enough to relax the second. An oscillating pair uses a weighted size of both fields.

[The colour gives the mean logarithmic gain per step in parts per million for the undamped wave u′ = −iωu + iαu with GeneralizedLawson() and all three rules.](@drawing:gain)

Over [gainSteps](@number) steps from one, the second rule changes the gain by up to about [gainChange](@number) parts per million on this grid with spacing [gainSpacing](@number) in both turns.

## A call fails

- If the method has no error estimate, supply `step` or choose a method with [`has_error_estimate`](@ref) equal to `true`. Remove tolerance and controller keywords when setting `step`.
- If a short step leaves the clock unchanged at a large start time, count time from a nearer origin. Shift any time-dependent forcing consistently.
- If the step collapses, inspect the last finite state with `observe`. Check that every rate entry is assigned and that `u` is unchanged. Look for a singularity before raising `max_steps`.
- If a random run rejects sample times, choose equal forward steps with every requested time at a step endpoint ([Jentzen2009](@cite)). Choose a one-step method without relaxation.
- If relaxation fails, verify conservation on the spatial grid and remove linear growth, damping and noise ([Ketcheson2019](@cite); [Ranocha2020](@cite)). Shorten a long step. At a very short step the energy difference can be lost to rounding. Read the [energy experiment](equation.md#Nonlinear-terms-and-energy) before choosing the invariant.
- If a restart disagrees, restore the saved state and the same equation. After editing either, start a new run at the saved time.
- If an implicit, IMEX, Gauss–Legendre or Preissmann box stage fails to converge, supply an analytic Jacobian (`jacobian!`) or a custom `solve!` on [`OperatorLinear`](@ref), shorten `step`, or relax only the inner linear tolerance once the nonlinear residual is under control (see [sharp fronts, implicit midpoint and IMEX](imex-ssp.md) and [symplectic, multi-symplectic and energy-stable methods](geometric.md)).
- If an energy-stable `SAV` or `IEQ` run hits the shift floor (`C0`), raise `C0` so that `E₁(u) + C0` stays strictly positive throughout the evolution; remember that `SAVBDF2` dissipates its two-level modified energy on undamped oscillators and use `modified_energy(stepper; history = false)` for the single-level diagnostic (see [symplectic-energy](@manual)).
- If a Lie-group, Magnus or Stiefel step loses accuracy or orthogonality, check whether `mode = :qr`, `:tangent` or `:skew` matches the generator of your `StiefelProblem`, and shorten `step` inside the dexpinv radius `‖hΩ‖ < 2π` (see [lie-group](@manual)).
- If `Parareal` or `ParaExp` stalls or loses accuracy, verify that the coarse propagator is stable on the slice length and check that `ParaExp` is applied only to linear problems whose forcing is independent of the state (see [high-order](@manual)).
