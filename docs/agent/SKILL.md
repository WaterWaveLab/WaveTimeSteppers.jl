<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaveTimeSteppers.jl agent skill

Use this guide when integrating wave, dispersive, stiff, geometric, manifold or high-precision differential equations with `WaveTimeSteppers.jl` without opening the PDF manual.

## Conventions and limits

- Semilinear equations take the form `du/dt = L u + N(u, t)` (+ `σ dW` under `WhiteNoise`). Constant `L` acts per mode via `DiagonalLinear(λ)`, `PairLinear(a, b, c, d)` or `NoLinear()`, or on general spaces via `MatrixLinear(A)` and matrix-free `OperatorLinear(apply!; solve!)`; damping has `Re λ < 0`.
- Dedicated problem types cover non-semilinear structure: `PartitionedProblem(dq!, dp!)`, `SplitProblem(flows...)`, `MultiSymplecticProblem(...)`, `EnergyProblem(...)`, `LieGroupProblem(A!)`, `LinearNonautonomousProblem(A!)` and `StiefelProblem(G!; mode = :qr | :tangent | :skew, track_R = false)`. All subtype `AbstractTimeProblem`.
- Rate functions (`nonlinear!`, `dq!`, `dp!`, `A!`, `G!`) write the full rate into their first argument in place without mutating the state. State arrays stay owned by the caller; `TimeStepper` owns work arrays and is not shared across threads.
- Clock precision is at least `Float64` (`promote_type(Float64, real_type(u))`). Distinct endpoints or nonzero durations that collapse to zero span in the clock's precision raise `ArgumentError`; count long times from a nearer origin.
- `WhiteNoise` requires fixed forward steps (`step = h > 0`), `saveat` on step endpoints only, and no `Relaxation` or `LawsonAdamsBashforth`. Set `σ = 0` on undamped `k = 0` modes (and Nyquist modes of even real grids).

## Method selection rule

- **Semilinear periodic waves:** measure `R = phase_ratio(u, problem, t)` on a typical mid-run state `u` in `Float64` (not at `t = 0` from rest):
  - `NoLinear()` or `R < 1`: use `LawsonDP54()`.
  - `R ⩾ 1` and not Korteweg–de Vries type: use `GeneralizedLawson(LawsonDP54(), 1)` (or degree `2` for slowly varying forces).
  - `R ⩾ 1` and Korteweg–de Vries type: keep the default `ETDRK43()` for nearly stationary trains, or benchmark `ETDRK43()` and `LawsonDP54()` by `run.evaluations` at equal error on a short trial window.
  - Tight tolerances (`rtol ⩽ 1e-8`) on stiff or bound modes (`R ⩾ 1`): try `ETDRK54()`.
  - Never trust `DingKang43()` or `ETDRK54FSAL()` without checking against `ETDRK43()` or `ETDRK54()`. Always move linear damping into `L`, cap `max_step` well below any explicit forcing period, and check critical runs at `rtol / 10`.
- **Sharp fronts, non-diagonal `L` and stiff diffusion:** use `SSPRK22()`, `SSPRK33()`, `SSPRK43()` or `SSPRK104()` for total-variation-diminishing explicit stages; `ImplicitMidpoint()` for A-stable symplectic implicit steps; `IMEXEuler()`, `IMEXARS222()`, `IMEXARS232()`, `IMEXARS233()`, `IMEXARS343()`, `IMEXARS443()`, `IMEXCNAB()` or `IMEXSBDF(1..4)` for stiff linear plus explicit nonlinear splits.
- **Symplectic, multi-symplectic and energy-stable flows:** use `SymplecticEuler()`, `StormerVerlet()`, `Yoshida4()`, `Yoshida6()`, `BlanesMoan4()`, `BlanesMoan6()` or `SymmetricComposition` on separable `PartitionedProblem` or `SplitProblem`; use `GaussLegendreRK(s)` on non-separable Hamiltonians; use `PreissmannBox()` with `multisymplectic_residual` on `MultiSymplecticProblem`; use `SAVCN()`, `SAVBDF2()`, `RelaxedSAV()`, `IEQCN()`, `IEQBDF2()` or `AverageVectorField()` on `EnergyProblem` (inspect `modified_energy` and `sav_variable`; note that `SAVBDF2` dissipates its two-level modified energy on undamped oscillators).
- **Lie groups, nonautonomous linear flows and Stiefel frames:** use `RKMK2()`, `RKMK3()`, `RKMK4()` on `LieGroupProblem`; `Magnus2()`, `Magnus4()`, `Magnus6()` and `CommutatorFree4()` on `LinearNonautonomousProblem`; `StiefelMidpoint()`, `StiefelRKMK4()` and `StiefelCayley()` on `StiefelProblem` (check `orthogonality_error` and `symplectic_frame_error`; helper utilities `matrix_exp`, `cayley_map`, `commutator`, `dexpinv`, `dcayinv`, `hat_so3`, `vee_so3`).
- **Arbitrary order, stiff order preservation and parallel-in-time:** use `SDC()` for spectral deferred correction; `TaylorMethod()` with `TaylorJet` and `taylor_eval` for arbitrary-precision automatic-differentiation series; `Parareal` (`parareal!`) and `ParaExp` (`paraexp!`) for parallel-in-time sweeps; `LaguerreStep(1..6)` for A-stable stiff-order-preserving stepping without order reduction.

## Core call patterns

- **High-level run:** `run = evolve!(u, problem, (t0, t1); method, rtol, atol, step, max_step, saveat, observe, stop_after, rng)`. Inspect `run.time`, `run.accepted`, `run.rejected`, `run.evaluations`, `run.samples` and `run.restart`.
- **Checkpointing and interpolation:** Tag a problem with `model = ...` and resume bit for bit with `evolve!(u, problem, run.restart; until, observe)`. Query interior step states non-mutatingly with `interpolate!(out, run.stepper, t)`.
- **Energy conservation and custom loops:** Wrap any one-step method in `Relaxation(method)` with `SemilinearProblem(...; energy = E)` for undamped conservative problems. Allocate `s = TimeStepper(problem, u; method)` once and call `step!(u, s, h)` or `adaptive_step!(u, s, h; rtol, atol)` for zero-allocation hardware-float loops.

## Tutorials and verification

Seven progressive tutorials live in `docs/examples/` (`tut_phase.jl`, `tut_hidden.jl`, `tut_longrun.jl`, `tut_stochastic_precision.jl`, `tut_imex_ssp.jl`, `tut_geometric.jl`, `tut_lie_highorder.jl`) and mirror `https://waterwavelab.org/docs/WaveTimeSteppers/`. Verify changes with `julia --startup-file=no --project=test test/runtests.jl` and `make tutorials`.
