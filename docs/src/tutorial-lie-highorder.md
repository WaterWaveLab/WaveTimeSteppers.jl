<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Which error should decide the time step?

Test a rotation against its geometry, a wave and a pendulum against exact solutions, and a parallel calculation against both its boundary changes and its final error.

## The decision and hand prediction

A rotating body can keep its shape and point the wrong way. A wave can keep its norm and arrive out of phase. Which quantity would reveal the error in your calculation?

Run the five steps in order in one Julia session with `WaveTimeSteppers` and the standard libraries `LinearAlgebra` and `Printf`. From the package directory, `julia -O0 -g0 --threads=2 --project=. docs/examples/tut_lie_highorder.jl` runs all five together. The examples use dimensionless quantities, angles in radians and the interval from zero to one.

## Step 1: Predict what a free rotation preserves

Let the rotation `Q ∈ SO(3)` take space coordinates to body coordinates, so the fixed space momentum `P = (1, 2, −1)` appears in the body as `L = QP`. With principal moments `(2, 3, 4)`, divide each component of `L` by its moment to obtain the angular velocity `Ω`. The inverse attitude satisfies `Q′ = −hat(Ω) Q`, where [`hat_so3`](@ref) maps a vector to its cross product matrix and [`vee_so3`](@ref) reverses that map. See [Hairer2002](@cite), Chapter VII, and the rigid body discussion in [Celledoni2003a](@cite).

The generator is skew, so differentiating `QᵀQ` gives zero. Starting from the identity predicts `det Q = 1` and the Casimir `‖L‖² = 6`. Give the generator to [`LieGroupProblem`](@ref) and the full matrix derivative to [`ClassicalRK4`](@ref). With `h = 1/16`, both [`RKMK4`](@ref) updates keep the spectral norm of `QᵀQ − I` below `10⁻¹⁴`. The classical Runge–Kutta defect reaches `1.76 × 10⁻⁸`. The two group updates use exponential and Cayley coordinates [Iserles2000](@cite). See [lie-algebra-maps](@manual) and [rkmk-methods](@manual).

[tut_lie_highorder-1](@example)

[The body rotates under a fixed angular momentum in space. Its three components in the moving axes change, yet their squared sum stays at six to roundoff with the exponential RKMK4 update.](@drawing:body_axes)

## Step 2: Check the wave itself and follow a growing frame

Use [`LinearNonautonomousProblem`](@ref) for a two-mode Schrödinger equation `y′ = A(t)y` with a skew-Hermitian generator [Blanes2009](@cite), Section 6.1. Differentiate `y(t) = (exp(−it) cos t, exp(it) sin t)` to check both rows of the example below. The two off-diagonal factors turn in opposite directions. Freezing the matrix loses some of that motion.

At the same step of `1/16`, all four methods preserve the norm to within `10⁻¹⁴`. The vector errors at time one range from `1.27 × 10⁻³` for [`Magnus2`](@ref) to `8.54 × 10⁻¹⁰` for [`Magnus6`](@ref). The two exponentials of [`CommutatorFree4`](@ref) give `1.82 × 10⁻⁷`, against `1.81 × 10⁻⁶` for [`Magnus4`](@ref) on this wave. See [Blanes2000](@cite), [Blanes2006](@cite) and [magnus-methods](@manual).

Now suppose only the expanding subspace and its growth matter. The first column of the six-dimensional Hamiltonian system grows as `exp(800t)`. The other two describe coupled oscillators. Continuous QR factorization [Bridges2001c](@cite) separates the directions `Q` from the upper triangular amplitudes `R`. In [`StiefelProblem`](@ref), set `symplectic = true` for a Lagrangian frame and `track_R = true` to store `z = log diag R`. The first logarithm reaches `800` even though the amplitude would overflow `Float64`.

The first three rows are positions and the last three are their conjugate momenta. For a Lagrangian frame, the columns must also have zero symplectic pairings [Chardard2011a](@cite) [Chardard2015](@cite). The diagnostic [`symplectic_frame_error`](@ref) takes the larger of the spectral norms of `QᵀQ − I` and `QᵀJQ`, with `J(q,p) = (p,−q)`. See [stiefel-methods](@manual).

[tut_lie_highorder-2](@example)

[The exact squared amplitudes cross near time 0.79. Symbols mark the sixteen Magnus2 steps and the initial state. Both modes together carry unit norm, even when their phases are inaccurate.](@animation:mode_transfer)

## Step 3: Try two requests that cannot work

The forced wave `u′ = iu + exp(it) + γ |u|²u` starts from rest. The cubic term vanishes there, yet for `γ = 1` the forcing changes with the state. Adding independent solutions would miss that interaction. The checks in [`ParaExp`](@ref) detect it and raise `ArgumentError`. A finite set of checks cannot establish independence for an arbitrary force. The superposition argument is in [Gander2013](@cite) and [parallel-time](@manual).

The pendulum obeys `q′ = p` and `p′ = −ω² sin q` [Hairer2002](@cite), Section I.1.3. Try choosing its step from a tolerance with [`SDC`](@ref) and zero correction sweeps. Only the Euler prediction exists, so there is no correction to measure. The call `has_error_estimate(lh_pred)` returns `false` and [`adaptive_step!`](@ref) raises `ArgumentError`. Classical RK4 on the body illustrates a quieter failure. The call succeeds even as the geometry drifts.

[tut_lie_highorder-3](@example)

## Step 4: Measure accuracy and convergence separately

Launch the pendulum from `(q,p) = (0,2ω)`. The separatrix is `q(t) = 2 atan(sinh(ωt))` and `p(t) = 2ω/cosh(ωt)`. Differentiation gives `p′ = −2ω² sinh(ωt)/cosh²(ωt)`, which equals `−ω² sin q` by the double-angle identity. This gives an independent reference for both components.

For `ω = 1`, construct the state at 256-bit precision before taking 256 steps with [`TaylorMethod`](@ref) of order 24. The final Euclidean error is `3.999 × 10⁻⁶⁴`. High-order Taylor integration uses arithmetic on series [Jorba2005](@cite) [Abad2012](@cite), so the same sine function must accept series arguments. See [taylor-methods](@manual).

Keep that precision to measure spectral deferred correction [Dutt2000](@cite) [Minion2003](@cite). Six sweeps follow the first-order prediction. Four right Radau nodes allow endpoint order seven. With 32 and 64 steps the respective errors are `1.046 × 10⁻¹⁵` and `8.169 × 10⁻¹⁸`. The base-two logarithm of their ratio gives `7.001`. See [sdc-methods](@manual).

Return to `Float64` and split the same interval into twelve parts with [`Parareal`](@ref) [Lions2001](@cite). The two-propagator iteration is given by Gander in [Carraro2015](@cite), equation (18). Use one coarse RK4 step per part and a fine step of at most `1/192`. Each entry of `residuals` records the largest absolute component change over all boundaries. At `ω = 1` the change falls below `10⁻¹⁴` in three iterations. At `ω = 3` it takes five, yet the final state error is still `3.64 × 10⁻⁹`. Does halving the fine step help?

Finally remove the cubic interaction by setting `γ = 0`. Multiplying the equation by `exp(−it)` gives `(exp(−it)u)′ = 1`, hence `u(t) = t exp(it)`. The superposition in [`paraexp!`](@ref) now applies and gives an error of `1.15 × 10⁻¹¹` at time one.

[tut_lie_highorder-4](@example)

[At left, classical RK4 loses orthogonality over sixteen steps. The defects of both RKMK4 rotations and both Lagrangian frames stay below `10⁻¹⁴`. The frame updates are StiefelRKMK4 and second-order StiefelCayley. At right, the largest Parareal update across twelve intervals falls below the dotted tolerance of `10⁻¹⁴` after three iterations for `ω = 1` and five for `ω = 3`.](@drawing:tut_lie_highorder)

## Step 5: Reverse the body and check the parallel run

Compare every saved boundary and every correction between serial and threaded fine solves. The two runs agree bit for bit here. Use deterministic, thread-safe forces when enabling `parallel = true`.

Now halve the fine step to `1/384` for `ω = 3`, keeping the same boundary tolerance. The final error falls to `2.21 × 10⁻¹⁰`, an improvement by a factor of `16.51`. This is close to the factor of sixteen predicted for fourth-order RK4.

Return to the body with [`StiefelMidpoint`](@ref) and `mode = :skew`. The change in kinetic energy is the midpoint angular velocity dotted with the change in body momentum. The latter is perpendicular to that velocity by the midpoint equation. The energy therefore stays constant to roundoff on the forward run. Reversing the step interchanges the endpoints and returns the body to its initial orientation. Group membership alone gives no such energy guarantee.

[tut_lie_highorder-5](@example)

Before a production run, fix the time units and the direction of the rotation map. Check the constraint and an independent solution error under step refinement. Store logarithmic growth when amplitudes would overflow. Use exponential superposition only for a prescribed force. For a nonlinear problem split across time, refine the fine solver even after the boundary changes have settled. The [measured defects and boundary changes](@data:tut_lie_highorder) reproduce both panels.
