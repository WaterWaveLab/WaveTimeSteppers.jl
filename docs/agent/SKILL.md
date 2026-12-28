<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaveTimeSteppers.jl agent skill

Use this guide when integrating semilinear wave equations with `WaveTimeSteppers.jl` without opening the PDF manual.

## Conventions and limits

- Equations take the semilinear form `du/dt = L u + N(u, t)` (+ `σ dW` under `WhiteNoise`). Constant `L` acts per mode via `DiagonalLinear(λ)`, `PairLinear(a, b, c, d)` or `NoLinear()`; damping has `Re λ < 0`.
- `nonlinear!(rate, u, t)` writes the full remainder into `rate` in place without mutating `u`. State arrays stay owned by the caller; `TimeStepper` owns work arrays and is not shared across threads.
- Clock precision is at least `Float64` (`promote_type(Float64, real_type(u))`). Distinct endpoints or nonzero durations that collapse to zero span in the clock's precision raise `ArgumentError`; count long times from a nearer origin.
- `WhiteNoise` requires fixed forward steps (`step = h > 0`), `saveat` on step endpoints only, and no `Relaxation` or `LawsonAdamsBashforth`. Set `σ = 0` on undamped `k = 0` modes (and Nyquist modes of even real grids).

## Method selection rule

- Measure `R = phase_ratio(u, problem, t)` on a typical mid-run state `u` in `Float64` (not at `t = 0` from rest):
  - `NoLinear()` or `R < 1`: use `LawsonDP54()`.
  - `R ⩾ 1` and not Korteweg–de Vries type: use `GeneralizedLawson(LawsonDP54(), 1)` (or degree `2` for slowly varying forces).
  - `R ⩾ 1` and Korteweg–de Vries type: keep the default `ETDRK43()` for nearly stationary trains, or benchmark `ETDRK43()` and `LawsonDP54()` by `run.evaluations` at equal error on a short trial window.
  - Tight tolerances (`rtol ⩽ 1e-8`) on stiff/bound modes (`R ⩾ 1`): try `ETDRK54()`.
- Never trust `DingKang43()` or `ETDRK54FSAL()` without checking against `ETDRK43()` or `ETDRK54()`. Always move linear damping into `L`, cap `max_step` well below any explicit forcing period, and check critical runs at `rtol / 10`.

## Core call patterns

- **High-level run:** `run = evolve!(u, problem, (t0, t1); method, rtol, atol, step, max_step, saveat, observe, stop_after, rng)`. Inspect `run.time`, `run.accepted`, `run.rejected`, `run.evaluations`, `run.samples` and `run.restart`.
- **Checkpointing and interpolation:** Tag `SemilinearProblem(...; model = ...)` and resume bit for bit with `evolve!(u, problem, run.restart; until, observe)`. Query interior step states non-mutatingly with `interpolate!(out, run.stepper, t)`.
- **Energy conservation and custom loops:** Wrap any one-step method in `Relaxation(method)` with `SemilinearProblem(...; energy = E)` for undamped conservative problems. Allocate `s = TimeStepper(problem, u; method)` once and call `step!(u, s, h)` or `adaptive_step!(u, s, h; rtol, atol)` for zero-allocation hardware-float loops.

## Tutorials and verification

Four progressive tutorials live in `docs/examples/` (`tut_phase.jl`, `tut_hidden.jl`, `tut_longrun.jl`, `tut_stochastic_precision.jl`) and mirror `https://waterwavelab.org/docs/WaveTimeSteppers/`. Verify changes with `julia --startup-file=no --project=test test/runtests.jl` and `make tutorials`.
