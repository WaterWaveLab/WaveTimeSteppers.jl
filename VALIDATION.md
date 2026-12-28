<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification and validation of WaveTimeSteppers.jl

WaveTimeSteppers.jl implements Lawson integrating-factor, generalized and modified Lawson, exponential time differencing, Adams–Bashforth, relaxation and split-kick stochastic time steppers for semilinear wave equations. Every method, error estimator, compensated clock, relaxation step and stochastic covariance is checked by automated tests against exact analytical solutions, independent reference values and high-precision arithmetic.

## Verification coverage

- **Independent reference values and orders of convergence.** Single-step and multi-step trajectories, embedded error estimates, scalar and two-field `φ_j` functions, golden-ratio coefficients and Runge–Kutta tree conditions are checked against independent high-precision references across `Float32`, `Float64`, `Double64` and `BigFloat` (`test/reference.jl`, `test/orders.jl`).
- **Linear evolution, coupled fields and `φ_j` stability.** Exact propagation of undamped, damped and two-field `PairLinear` systems, polynomial-fitting stability gates, cancellation-free `φ_j` evaluation near nonzero multiples of `2πi`, overflow-safe high-precision scaling and explicit non-finite domain conventions are verified (`test/linear.jl`).
- **Step control, hidden damping and restarts.** Adaptive step acceptance, `SteadyController` and `PIController` laws, the parabola-residual warning on fast hidden damping, `DingKang43` and `ETDRK54FSAL` blind-spot checks, bit-for-bit serialized `EvolutionRestart` resumption and `interpolate!` accuracy are checked (`test/stepping.jl`, `test/restarts.jl`, `test/messages.jl`).
- **Energy relaxation and compensated clocks.** Invariant-preserving `Relaxation` wrappers, non-conservative damping guards, compensated `Moment` arithmetic across forward, backward and paused journeys, and explicit rejection of distinct endpoints or nonzero durations that collapse in the clock's precision are checked (`test/relaxation.jl`, `test/clock.jl`).
- **Stochastic white noise and multi-device execution.** Exact linear transition covariances for `DiagonalLinear` and `PairLinear`, second-order weak convergence on nonlinear SDEs, extreme-rate and tiny-step standard-deviation scaling without underflow or silent zeroing, zero-allocation hardware-float steps, `JLArrays` GPU execution without scalar indexing and `phase_ratio` invariance are verified (`test/noise.jl`, `test/precision.jl`, `test/devices.jl`, `test/ratio.jl`).
- **Tutorials, manual and web-page parity.** All examples in docstrings, `README.md`, `llms.txt` and the four progressive tutorials (`docs/examples/tut_*.jl`) execute cleanly on Julia 1.10 and stable Julia, and `make check` verifies that every number, table, figure, example output, citation and cross-reference agrees between the PDF manual and the online pages (`test/readers.jl`).

## Scope and numerical limits

Fixed-step zero-allocation guarantees apply to preallocated hardware floating-point loops (`Float32`, `Float64`) after warmup, not to arbitrary-precision `BigFloat` steps, setup or sample storage. Adaptive error estimates control local step differences rather than global errors; verify critical runs by tightening `rtol` and refining the spatial grid, and never rely on endpoint-reusing pairs (`DingKang43`, `ETDRK54FSAL`) without cross-checking against `ETDRK43` or `ETDRK54`.

## Running the verification suite

Run all test groups from the repository root with Julia 1.10 or later:

```sh
julia --startup-file=no --project=test -e 'using Pkg; Pkg.instantiate(); include("test/runtests.jl")'
```

Run all four progressive tutorials directly:

```sh
make tutorials
```
