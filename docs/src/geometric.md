<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Which law should a wave step preserve?

Choose a method by the quantity you need to trust over many periods. Two methods of the same order can give different amplitudes even for one free wave. See [symplectic-energy](@manual) for an exact comparison.

| What matters | Method to try | What to check |
| :-- | :-- | :-- |
| Phase area with separate drift and kick | `StormerVerlet()` | Compare phase at half the step and watch for bounded energy oscillations. |
| Phase area with coupled position and momentum | `GaussLegendreRK(2)` | Check the implicit solve and any quadratic invariant. |
| Local transport of a two-form | `PreissmannBox()` | Check the signed residual in every cell on two tangent solutions. |
| A quadratic auxiliary energy | `SAVCN()` or `IEQCN()` | Track the modified and physical energies separately. |
| Decay with two levels of history | `SAVBDF2()` or `IEQBDF2()` | Compare paired energies after startup with a fixed step and nonnegative `L`. |
| The original nonlinear energy | `AverageVectorField()` | Check the chord quadrature and the nonlinear solve independently. |

Give `evolve!` a constant `step` in time units. These methods have no embedded error estimate. Halve the step and compare the phase and amplitude at the same time. All examples below are dimensionless.

## When can I split the Hamiltonian?

For `H = T(p) + V(q)`, give `PartitionedProblem` the rates `dq!(out,q,p,t)` and `dp!(out,q,p,t)` in state order. A drift reads only momentum and time. A kick reads only position and time. The default velocity form of Störmer–Verlet takes a half kick, a full drift and a half kick, as in [Hairer2003](@cite). Try one unit step from rest.

```jldoctest
using WaveTimeSteppers

osc = PartitionedProblem((v,q,p,t) -> copyto!(v,p), (f,q,p,t) -> (f .= .-q))
u = (q = [1.0], p = [0.0])
step!(u, TimeStepper(osc, u), 1.0)
@assert (u.q[1], u.p[1]) == (1/2, -3/4)
sum(abs2, u.q) + sum(abs2, u.p) == 13/16

# output

true
```

The map preserves phase area although the energy fell to `13/16` of its initial value. For exact subflows use `SplitProblem(flow1!, flow2!, ...)`. Each `flow!(u,t,h)` acts in place for a signed duration. Only the first advances the clock, following the convention of [McLachlan2002](@cite). The higher orders of [Yoshida1990](@cite) and [Blanes2002](@cite) require backward substeps. Avoid them for irreversible diffusion. For a custom symmetric composition verify the requested order yourself. See [symplectic-splittings](@manual) for the coefficients and proof.

```@docs
PartitionedProblem
SplitProblem
SymplecticMethod
SymplecticEuler
StormerVerlet
Yoshida4
Yoshida6
BlanesMoan4
BlanesMoan6
SymmetricComposition
```

## What if both rates depend on both fields?

Use `GaussLegendreRK(s)` with a partitioned or semilinear problem. One stage gives implicit midpoint. With `s ⩾ 1` stages the order is `2s`. The exact stage solution preserves quadratic first integrals and is symplectic for canonical Hamiltonian systems, as shown in [Hairer2002](@cite). See [gauss-legendre-rk](@manual) for the proof.

For example, the mixed term in `H = (q² + q p + p²)/2` couples the two rates. This step checks the quadratic energy directly.

```jldoctest
using WaveTimeSteppers

coupled = PartitionedProblem((v,q,p,t) -> (v .= p .+ q ./ 2),
                             (f,q,p,t) -> (f .= .-q .- p ./ 2))
pair = (q = [1.0], p = [0.0])
step!(pair, TimeStepper(coupled, pair; method = GaussLegendreRK(2)), 0.5)
q1, p1 = pair.q[1], pair.p[1]
abs(q1^2 + q1*p1 + p1^2 - 1) < 1e-13

# output

true
```

The automatic solver starts with fixed-point iteration and can switch to dense Newton. Choose `solver = :fixedpoint` to avoid the dense matrix. A supplied `jacobian(J,y,t)` must include the linear part and starts Newton immediately. Shorten the step if convergence fails.

```@docs
GaussLegendreRK
```

## What does a space–time cell conserve?

For `M zₜ + K zₓ = ∇S(z)` supply real skew-symmetric matrices and a local `gradS!(out,z)`. Store one real column per node of a uniform periodic grid. Give `dx` in length units and omit the repeated endpoint. Prefer an odd number of nodes to avoid a mode hidden by averaging. The box solves all cells together by dense Newton iteration.

The law of [Bridges2001](@cite) balances two variations averaged along each edge. In this linear example `M = K` and the gradient vanishes. A unit step moves the pulse one cell to the right. Both perturbations obey the same equation as the state.

```jldoctest
using WaveTimeSteppers

M = [0 -1; 1 0]
box = MultiSymplecticProblem(M, M, (g,z) -> fill!(g, 0); dx = 1)
advance(A) = step!(copy(A), TimeStepper(box, A), 1.0)
Z = zeros(2, 3)
U = [1.0 0 0; 0 0 0]
V = [0.0 0 0; 1 0 0]
U1, V1 = advance(U), advance(V)
@assert U1 ≈ circshift(U, (0, 1))
R = multisymplectic_residual(box, Z, advance(Z), U, U1, V, V1, 1.0)
maximum(abs, R) < 1e-13

# output

true
```

The second cell gains `1/4` across its left edge and loses nothing through its right edge. The increase in its time component cancels the signed flux difference. The result has one signed value per cell, including the last cell across the periodic boundary. For a nonlinear field supply two solutions of the linearised box at the same step. See [multisymplectic-box](@manual) for the proof and the matrices for sine-Gordon, Korteweg–de Vries and nonlinear Schrödinger waves.

```@docs
MultiSymplecticProblem
PreissmannBox
multisymplectic_residual
```

## Which energy should I record?

Use `EnergyProblem(G, L, E1, gradient!)` for `u′ = G(Lu + ∇E₁(u))`. The constant operator `L` must be self-adjoint in the real inner product used by the gradient. Use skew-adjoint `G` for Hamiltonian waves. For negative semidefinite `G` set `dissipative = true` and advance forwards. Use `WaveTimeSteppers.energy(problem,u)` for the original energy. For matrix-free scalar auxiliary or average vector field solves supply `combined_linear` for the product `G L`.

The scalar auxiliary variable of [Shen2018](@cite) starts at `√(E₁(u) + C0)`. Keep the radicand positive even at predicted states. Compare `sav_variable(s)` with that root. The relaxation of [Jiang2022](@cite) can reach it only when the modified energy law permits. The pointwise method of [Yang2016a](@cite) needs `potential_density` and `potential_derivative` with the shape of the state. Keep every shifted density positive. Use the same uniform `quad_weight` in the density sum and any custom inner product.

Crank–Nicolson controls a single modified energy. The second-order backward difference controls a paired energy and can damp even a Hamiltonian wave. Start comparisons after the first Crank–Nicolson step and restart them when the length changes. On the same oscillator as above write `w = q + i p`, so `w′ = −i w`.

```jldoctest
using WaveTimeSteppers

rot = EnergyProblem(DiagonalLinear(-im), DiagonalLinear(1),
                    w -> 0.0, (g,w) -> fill!(g, 0))
w = ComplexF64[1]
s = TimeStepper(rot, w; method = SAVBDF2())
step!(w, s, 1.0)
@assert modified_energy(s) ≈ 9/10
step!(w, s, 1.0)
@assert modified_energy(s) ≈ 99/130
@assert modified_energy(s; history = false) ≈ 61/130
WaveTimeSteppers.energy(rot, w) / (1/2) ≈ 61/65

# output

true
```

For the original energy use the default average vector field rule of [Quispel2008](@cite). The analysis of [Celledoni2012](@cite) gives a dissipation law for gradient flows. With exact solves, `quad_order = m` Gauss points suffice for polynomial energies of degree at most `2m`. Two nodes therefore suffice for a quartic oscillator. Here the gradient is cubic in the two real coordinates.

```jldoctest
using WaveTimeSteppers

quartic = EnergyProblem(DiagonalLinear(-im), (g,z) -> (g .= abs2.(z) .* z);
                        energy = z -> sum(abs2, abs2.(z)) / 4)
z = ComplexF64[1]
evolve!(z, quartic, 1.0; step = 0.1, method = AverageVectorField(quad_order = 2))
abs(WaveTimeSteppers.energy(quartic, z) - 1/4) < 1e-13

# output

true
```

For other potentials test higher quadrature orders. The optional `jacobian(J,u)` here differentiates only the nonlinear gradient. See [energy-stable](@manual) for the energy identities, the two linear solves and the scalar relaxation bound.

```@docs
EnergyProblem
EnergyStableMethod
SAVCN
SAVBDF2
RelaxedSAV
IEQCN
IEQBDF2
AverageVectorField
modified_energy
sav_variable
default_energy_inner
```

