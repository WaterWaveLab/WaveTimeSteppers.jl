<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Which law should a geometric time step respect?

The orbit starts with a puzzle. Classical Runge–Kutta gives a smaller energy error than Verlet in the first period, yet loses over a fifth of the initial energy magnitude in a hundred periods. A second puzzle arises in a dissipative flow. The energy reported by a stable method can decrease while the energy of the field increases.

## The decision and hand prediction

Decide what the calculation must reproduce. A Hamiltonian orbit transports oriented area in phase space. A wave can transport that area across neighbouring cells. A gradient flow dissipates energy. Each statement calls for a different test. Run the five blocks in order in one Julia session as on [the first page](index.md). The complete script in `docs/examples/tut_geometric.jl` uses only `WaveTimeSteppers` and the standard libraries `LinearAlgebra` and `Printf`. All variables are dimensionless.

## Step 1: Predict the invariants of an eccentric orbit

Start the Kepler problem at closest approach with eccentricity `e = 0.6` and unit semimajor axis, as in [Hairer2002](@cite), Eq. (I.2.11). The initial position `q = (0.4, 0)` and momentum `p = (0, 2)` give `H = |p|²/2 − 1/|q| = −0.5` and `L = q₁p₂ − q₂p₁ = 0.8`. A drift adds a multiple of `p` to `q` and a central kick adds a multiple of `q` to `p`. Each leaves `L` unchanged. Expect roundoff in angular momentum and small oscillations in energy.

The example helper builds a [`PartitionedProblem`](@ref) with its default setting `mixed = false`. Take 64 equal steps per exact period `2π`. The largest relative energy errors over 100 periods are `7.543 × 10⁻²` for [`StormerVerlet`](@ref) ([Hairer2003](@cite), p. 401), `6.795 × 10⁻³` for [`Yoshida4`](@ref) ([Yoshida1990](@cite), Eq. (4.6)) and `1.359 × 10⁻⁶` for [`BlanesMoan6`](@ref) ([Blanes2002](@cite), Table 2). All three return below a tenth of their first peak in the second half of the run. The angular momentum errors stay below `10⁻¹²`. See [symplectic-splittings](@manual) and [Hairer2002](@cite), Theorem IX.8.1, for the role of small fixed steps.

[tut_geometric-1](@example)

[The first classical RK4 orbit starts at closest approach to the force centre marked by a cross. Circles mark every fourth step. Their spacing shrinks as the body slows near the far end of the ellipse.](@drawing:orbit_speed)

## Step 2: Test the step when position and momentum couple

Use [`SemilinearProblem`](@ref) for Kutta’s [`ClassicalRK4`](@ref) ([Hairer1993a](@cite), Table 1.2) with the same rates. Its first peak is only `1.982 × 10⁻³`. By the end, `(H − H₀)/|H₀| = −0.20724`. The peak errors for [`GaussLegendreRK`](@ref) with two and three stages are `1.079 × 10⁻⁴` and `2.151 × 10⁻⁶`.

Now set `mixed = true` for `H = (|p|² + |q|²)/2 + q₁p₂/2 + q₁⁴/4`. Even with `p` held fixed, `q₂′ = p₂ + q₁/2` changes as `q₁` moves. A drift of length `τ` evaluated only at its start misses `τ²p₁/4`. Deliberately applying the same separable updates exposes the error.

Measure the largest entry in absolute value of `DᵀJD − J`, where `D` is the Jacobian of one step and `J` is the canonical matrix. Centred differences with increment `10⁻⁵` at `(0.7, 0.3, 0.2, −0.4)` and step `0.25` give defects above `0.01` for all three splittings. Both Gauss defects are below `10⁻⁹`. This numerical check illustrates the exact result for solved Gauss stages in [gauss-legendre-rk](@manual) and [Hairer2002](@cite), Theorem VI.4.2.

[tut_geometric-2](@example)

[Each dashed path covers the latest 64 classical RK4 steps, one exact period. The square marks the endpoint. The orbit contracts as the energy falls by more than a fifth of its initial magnitude.](@animation:orbit_drift)

## Step 3: Expose two ways to lose the energy law

Consider the Allen–Cahn equation of [Celledoni2012](@cite), Example 8, here on a periodic ring of 16 sites with unit spacing. Set `(Lu)ⱼ = 4(2uⱼ − uⱼ₋₁ − uⱼ₊₁)` and `F(x) = (x² − 1)²/4`. The field follows `u′ = −Lu + u − u³` and dissipates `E(u) = uᵀLu/2 + ∑ⱼ F(uⱼ)`. The alternating part of the initial data sees a diffusion rate of `−16`. At `h = 0.4` the largest absolute field value under RK4 jumps to `92.68` and then `6.394 × 10¹³¹`.

Give [`EnergyProblem`](@ref) the mobility `G = −I`. The scalar auxiliary variable (SAV) method [`SAVCN`](@ref) follows [Shen2018](@cite) and [Shen2019](@cite). The method [`RelaxedSAV`](@ref) adjusts that scalar following [Jiang2022](@cite), Scheme 3.2. The invariant energy quadratization method [`IEQCN`](@ref) uses an auxiliary at each site following [Yang2016a](@cite), pp. 305–306. Their modified energy `Q` cannot increase at any positive step here with exact solves. The observed decrease of `E` over these 20 steps is a separate test.

Switch to the unit oscillator `q′ = p`, `p′ = −q` from `(1, 0)`. With two unit steps, SAVCN and the average vector field method [`AverageVectorField`](@ref) of [Quispel2008](@cite), Eq. (3), preserve `E = 1/2` to roundoff. The Crank–Nicolson start of [`SAVBDF2`](@ref) gives `(3, −4)/5`. The second step gives `(−11, −62)/65`, so `E₂/E₀ = 61/65`. The two-level energy decreases from `9/10` to `99/130`. Its loss equals `|u₂ − 2u₁ + u₀|²/4 = 9/65` even though the mobility is skew. See [energy-stable](@manual).

[tut_geometric-3](@example)

[The left panel shows the peak relative energy error in each exact Kepler period. The RK4 error grows past the Verlet band while the Yoshida, Blanes–Moan (BM) and two-stage Gauss bands stay lower. The right panel shows the original Allen–Cahn energy at every step of length 0.4. All four curves descend, even though the methods control different energies.](@drawing:tut_geometric)

## Step 4: Check local transport and recover the physical energy

For the sine-Gordon equation `uₜₜ − uₓₓ = −sin(u)`, use `z = (u, uₜ, uₓ)` in [`MultiSymplecticProblem`](@ref), with the spatial sign convention explained in [multisymplectic-box](@manual) and [Moore2003a](@cite), p. 400. Set the initial slope of the cosine with the box wavenumber `2 tan(Δx/2)/Δx` ([Frank2006](@cite), Eq. (3.6)). This makes its edge average equal the difference quotient of the displacement.

Advance [`PreissmannBox`](@ref) on nine periodic nodes. Then advance two variations, a uniform displacement and a cosine velocity, replacing the sine by its derivative at each cell centre times the displacement variation. The diagnostic [`multisymplectic_residual`](@ref) adds the time change of oriented area to its outward spatial flux per unit length. The law of Bridges and Reich ([Bridges2001](@cite), Theorem 1) predicts zero. The largest measured cell defect stays below `10⁻¹³`.

Return to Allen–Cahn. The largest gap `|Q − E|` falls from `1.600` to below `10⁻¹³` with relaxation. For a skew mobility there may be no freedom to correct the scalar. On the oscillator with `E = (q² + p²)/2 + (q⁴ + p⁴)/4` both scalar methods keep `Q` near `0.75` yet reach the same gap of `1.536 × 10⁻²`. The average vector field method (AVF) integrates the cubic gradient exactly along each chord ([Celledoni2012](@cite), Theorem 1). Its maximum physical energy error over 100 steps of length `0.1` stays below `10⁻¹³`.

[tut_geometric-4](@example)

## Step 5: Check the boundaries before a production run

Use [`SplitProblem`](@ref) when exact signed subflows are available ([McLachlan2002](@cite), Eq. (1.4)). Compose oscillator kicks and drifts with [`SymmetricComposition`](@ref) and Yoshida’s three weights. The result agrees with `Yoshida4()` and a backward step returns to the start within `10⁻¹⁴`. Check that every subflow admits the negative middle step before using these weights.

Compare the default [`modified_energy`](@ref) for BDF2 only after startup on equal steps. The call `modified_energy(s; history = false)` gives the single-state value `61/130` here, equal to `WaveTimeSteppers.energy(problem, u)` for this quadratic oscillator. On the ring, raising the step to `0.6` lets the relaxed method increase `E` by `2.891 × 10⁻²` in one step while `Q` stays nonincreasing.

For a new wave, check separability before splitting, use Gauss for mixed canonical rates, and supply two tangent solutions for a local box law. Track both energies for auxiliary methods. Choose AVF when the original balance matters and verify its quadrature and solve tolerances. Halve the step and compare phase and amplitude at equal times before trusting a long run. Download the [Kepler peaks and Allen–Cahn energies](@data:tut_geometric).

[tut_geometric-5](@example)
