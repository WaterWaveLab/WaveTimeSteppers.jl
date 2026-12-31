<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.3.2

Collect Linux stable test coverage via `Pkg.test(coverage = true)` with Codecov
upload in GitHub Actions and prepare untagged registration for Julia's `General`
registry.

## 0.3.1

- Add seven new static SVG illustrations (`soliton_modes`, `fast_turn`, `noisy_paths`, `pulse_cells`, `orbit_speed`, `triad_actions`, and `body_axes`) and seven synchronized animations (`soliton_travel`, `missed_decay`, `breather_focus`, `ensemble_law`, `pulse_sign`, `orbit_drift`, and `mode_transfer`) as looping GIFs for the online documentation paired with multi-panel static key-frame SVG montages in the Typst manual across all seven tutorials.

## 0.3.0

- Extend `WaveTimeSteppers.jl` with all five planned post-opening integrator families (78 new exported names, zero new package dependencies, full generic floating-point precision from `Float32` to arbitrary-precision `BigFloat` on Julia 1.10 and later) under `AGPL-3.0-only` with an optional commercial licence through Eudaemonic Enterprises Inc.:
  - **General linear operators, SSP, implicit midpoint and IMEX:** add `AbstractTimeProblem`, `MatrixLinear`, `OperatorLinear`, `SSPMethod`, `SSPRK22`, `SSPRK33`, `SSPRK43`, `SSPRK104`, symplectic `ImplicitMidpoint`, `IMEXMethod`, `IMEXEuler`, `IMEXARS222`, `IMEXARS232`, `IMEXARS233`, `IMEXARS343`, `IMEXARS443`, `IMEXCNAB` and `IMEXSBDF(1..4)`.
  - **Symplectic, multi-symplectic and energy-stable methods:** add `PartitionedProblem`, `SplitProblem`, `SymplecticMethod`, `SymplecticEuler`, `StormerVerlet`, `Yoshida4`, `Yoshida6`, `BlanesMoan4`, `BlanesMoan6`, `SymmetricComposition`, arbitrary-stage `GaussLegendreRK(s)`, `MultiSymplecticProblem`, `PreissmannBox`, `multisymplectic_residual`, `EnergyProblem`, `EnergyStableMethod`, `SAVCN`, `SAVBDF2`, `RelaxedSAV`, `IEQCN`, `IEQBDF2`, `AverageVectorField`, `modified_energy`, `sav_variable` and `default_energy_inner`.
  - **Lie-group, Magnus and Stiefel-frame integrators:** add `matrix_exp`, `cayley_map`, `commutator`, `commutator!`, `dexpinv`, `dcayinv`, `hat_so3`, `vee_so3`, `LieGroupMethod`, `LieGroupProblem`, `LinearNonautonomousProblem`, `RKMK2`, `RKMK3`, `RKMK4`, `Magnus2`, `Magnus4`, `Magnus6`, `CommutatorFree4`, `StiefelProblem`, `StiefelMidpoint`, `StiefelRKMK4`, `StiefelCayley`, `orthogonality_error` and `symplectic_frame_error`.
  - **Deferred correction, arbitrary-precision Taylor, parallel-in-time and Laguerre stepping:** add `SDC`, `TaylorJet`, `taylor_eval`, `TaylorMethod`, `Parareal`, `PararealResult`, `parareal!`, `ParaExp`, `ParaExpResult`, `paraexp!` and clean-room `LaguerreStep(1..6)` (crediting Ahmad Deeb and Vladimir Parezanović in `CONTRIBUTORS.md`).
- Expand the synchronized documentation to a 205-page Typst manual, twenty-one searchable web pages with plain-text twins, and seven five-act assertion-checked tutorials (`tut_imex_ssp.jl`, `tut_geometric.jl` and `tut_lie_highorder.jl` added), documenting three corrections to published literature (`Causley2016` Theorem 6(3) third-order Laguerre A-stability, `Blanes2009` equations (253) and (294) misprints, and the exact two-level energy dissipation of `SAVBDF2` on undamped oscillators).

## 0.2.0

- Relicence `WaveTimeSteppers.jl` from `MIT` to `AGPL-3.0-only` (free for academic, educational, open-source, and non-commercial research use) paired with an optional commercial licence handled through Eudaemonic Enterprises Inc. (`COMMERCIAL.md`); previously published `v0.1.0` and `v0.1.1` snapshots remain under their original `MIT` licence.

## 0.1.1

- Add verified primary bibliographic citations across all public Julia docstrings (`src/**/*.jl`), online pages, tutorials, model catalogue entries, and the 129-page PDF manual (`refs.bib` expanded from 78 to 80 verified works), linked directly to the permanent sidebar Bibliography.
- Include the standard `TagBot` workflow for Julia General registry releases.

## 0.1.0

- Specify the linear operator, nonlinear rate and optional energy or noise with `SemilinearProblem`.
- Assign one linear multiplier per mode with `DiagonalLinear`.
- Couple two fields by a two-by-two matrix per mode with `PairLinear`.
- Specify an equation without a separate linear term with `NoLinear`.
- Add random forcing at equal forward steps with `WhiteNoise`.
- Find the four forms of an equation and nine equations to start from on the page of models, each with its symbols, laws, an exact solution, its source and a working call.
- Read every method written out in the manual and on a page of its own, with its formula, its coefficients, the proof of its order, its limits and its source.
- Expose the arrays in a state with `components`.
- Prepare reusable working storage for a method with `TimeStepper`.
- Read the stepper clock with `current_time`.
- Advance the state in place by one prescribed step with `step!`.
- Use `adaptive_step!` to retry a step until it meets tolerance or reaches the retry limit.
- Use `interpolate!` to sample inside the last accepted step without changing its history.
- Integrate, sample, pause or resume a run with `evolve!`.
- Save one call in each adaptive step with `DingKang43`, an option whose estimate of the error can be blind.
- The adaptive pairs `ETDRK43` and `Krogstad43` warn once when a force rotating with a fast wave may escape the error estimate and change the solution by more than twenty tolerances in one step.
- Inspect the final time, the samples, the step counts and the number of calls to the nonlinear term with `Evolution`.
- Preserve state, pending sample times, history and random generator for continuation with `EvolutionRestart`. A problem with a `model` is recognised, and its restart refuses another one.
- Integrate the linear part exactly and apply classical fourth-order stages in the moving frame with `LawsonRK4`.
- Add a third-order companion to the fourth-order Lawson step with `LawsonRK43`.
- Pair a third-order step and a second-order estimate with `LawsonBS32`.
- Use the Cash–Karp pair for undamped waves with `LawsonCashKarp54`.
- Use `LawsonDP54`, the default pair of orders five and four for problems without a linear part.
- Use the Tsitouras pair of orders five and four with `LawsonTsit54`.
- Select an embedded pair of order six through nine with `LawsonVerner`.
- Turn an explicit Runge–Kutta formula of your own into a Lawson method with `LawsonRungeKutta`, which works out its orders and names a misprint in its table.
- Reuse past rates in equal steps of order three or four with `LawsonAdamsBashforth`.
- Apply classical fourth-order stages to the complete equation with `ClassicalRK4`.
- Use `ModifiedLawson` to integrate a Taylor polynomial of the forcing with derivatives estimated from the previous step.
- Fit the forcing at the present and preceding accepted times with `GeneralizedLawson`, which defaults to `LawsonDP54()` and a quadratic fit.
- Shift the rotating frame by the mean nonlinear frequency with `OptimizedLawson`.
- Combine exponential Heun and Euler steps for an error estimate with `ETDHeun21`.
- Advance with the fourth-order formula of Cox and Matthews using `ETDRK4`.
- Use `ETDRK43`, the default pair of orders four and three for problems with a linear part.
- Use the fourth-order exponential formula ETDRK4-B with `Krogstad4`.
- Add a third-order estimate to the Krogstad step with `Krogstad43`.
- Use a five-stage exponential formula for strong damping with `HochbruckOstermann4`.
- Add the seven-call fifth-order exponential pair `ETDRK54`, using a golden-ratio seventh stage whose error estimate sees every single turning force.
- Add the six-call endpoint-reusing fifth-order exponential pair `ETDRK54FSAL`, with documented blind spots at roots of `tan(θ/2) = θ/2` and at four whole turns.
- Use `Relaxation` to correct the state and elapsed time together for a conserved energy, in the physical or interaction frame.
- Keep the length of the step while it is about right with `SteadyController`, the default for problems with a linear part.
- Choose the next step from the last error with `ElementaryController`.
- Combine the last two errors with `PIController`, the default for problems without a linear part.
- Smooth step changes using two errors and the preceding step ratio with `H211b`.
- Apply a digital filter to the proportional and integral response with `H211PI`.
- Evaluate exponential integrator functions at real or complex arguments with `phi`.
- Measure with `phase_ratio` whether the force turns with the free waves, a number from which you can choose a method.
- Query the order of a method with `method_order`.
- Check whether a method supplies an error estimate with `has_error_estimate`.
