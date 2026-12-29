<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Sharp fronts, conservative waves and stiff linear terms

Choose a time step by deciding what it must preserve and which modes it must damp. The manual compares the choices on two modes in [stiff-imex](@manual).

| What the wave needs | Method to try | What limits the step |
| :-- | :-- | :-- |
| A sharp front with a known forward Euler bound | `SSPRK33()` or `SSPRK43()` | The full rate must satisfy the bound. |
| Constant amplitude for a free oscillation | `ImplicitMidpoint()` | Resolve the phase and converge the midpoint solve. |
| Rapid decay of stiff linear modes | `IMEXARS222()` or `IMEXARS443()` | Resolve the explicit force and check its stability. |
| One linear solve per step after starting | `IMEXCNAB()` or `IMEXSBDF(2)` | Keep the step fixed. Choose the latter for strong damping. |

Use `SemilinearProblem(rate!, L)` for `u′ = L u + N(u,t)` with constant `L`. The function `rate!(out, u, t)` writes only `N(u,t)` into `out`. Both terms have units of state per unit time. Choose the method explicitly and give `evolve!` a positive `step` in time units. These methods have no embedded error estimate. Halve the step and compare the quantity you need at the same time.

## What happens to a difference between two cells?

Two cells exchange water at unit rate in dimensionless time. Their sum stays fixed and their difference decays as `exp(−2t)`. A negative difference means that the initially fuller cell has become the emptier one.

```jldoctest exchange
using WaveTimeSteppers

A = [-1.0 1.0; 1.0 -1.0]
p = SemilinearProblem((r, u, t) -> fill!(r, 0), MatrixLinear(A))

function contrast(p, method, h)
    u = [1.0, 0.0]
    step!(u, TimeStepper(p, u; method = method), h)
    @assert sum(u) ≈ 1
    return u[1] - u[2]
end

@assert contrast(p, SSPRK22(), 1.0) ≈ 1
@assert contrast(p, ImplicitMidpoint(), 10.0) ≈ -9/11
contrast(p, IMEXEuler(), 10.0) ≈ 1/21

# output

true
```

With `h = 1`, forward Euler swaps the cells. Two swaps bring them back, so `SSPRK22()` respects the bound even though it misses the decay. With `h = 10`, midpoint reverses the difference and keeps `9/11` of its size. Implicit–explicit Euler leaves `1/21` with the correct sign. The exact fraction is only `exp(−20)`.

## How do I supply a linear solve?

Use `MatrixLinear(A)` for a nonempty square matrix on one field. The shifted solve uses a dense LU factorisation, reused for the same shift. Keep the matrix fixed. For a large grid, supply `OperatorLinear(apply!, solve!)` to avoid forming the matrix. The first function writes `L u` and the second solves `(I − α L) out = b`. Both leave their inputs unchanged. The shift `α` has units of time.

For the same two cells, reuse `contrast` from the first example. The sum passes through the solve unchanged and the difference is divided by `1 + 2α`.

```jldoctest exchange
function exchange!(out, u)
    d = u[1] - u[2]
    out[1], out[2] = -d, d
end

function shifted!(out, b, α)
    iszero(α) && return copyto!(out, b)
    iszero(1 + 2α) && throw(DomainError(α))
    s, d = b[1] + b[2], (b[1] - b[2]) / (1 + 2α)
    out[1], out[2] = (s + d)/2, (s - d)/2
end

L = OperatorLinear(exchange!, shifted!; growth = (-2, 0))
q = SemilinearProblem((r, u, t) -> fill!(r, 0), L)
contrast(q, IMEXEuler(), 10.0) ≈ 1/21

# output

true
```

The optional pair `growth = (low, high)` bounds the real parts of the eigenvalues. Report a failed solve in the callback. The built-in solvers raise `DomainError` on a singular shift. The Lawson and exponential time differencing methods require matrix functions that these two representations do not supply. See [matrix-operator-linear](@manual).

```@docs
MatrixLinear
OperatorLinear
```

## How far can a front move?

Find a positive forward Euler limit `h_FE` for the **full** rate at every stage time. The strong-stability-preserving methods inherit its convex bound for `h ⩽ C h_FE`. The coefficient `C` is one for `SSPRK22()` and `SSPRK33()`, two for `SSPRK43()` and six for `SSPRK104()`. No such guarantee follows from checking the advection term alone. See [ssp-methods](@manual) for the proof and the stages of [Shu1988a](@cite), [Gottlieb2001](@cite), [Spiteri2002](@cite), [Ketcheson2008](@cite) and [Ketcheson2009](@cite).

```@docs
SSPMethod
SSPRK22
SSPRK33
SSPRK43
SSPRK104
```

## When should a wave keep its amplitude?

An exact implicit midpoint step preserves quadratic invariants ([Hairer2002](@cite)). A free mode with `hλ = 2i` advances through `π/2` radians instead of two. A smaller step reduces this phase error. The option `tol` controls the midpoint residual. If iteration raises `DomainError`, reduce the step or pass `jacobian = jacobian!` for the derivative of `N` alone. An action on a vector uses the GMRES iteration of [Saad1986](@cite). See [implicit-midpoint](@manual).

```@docs
ImplicitMidpoint
```

## Which linear modes should decay?

The implicit–explicit (IMEX) methods treat `L` implicitly and `N` explicitly. The Runge–Kutta pairs of [Ascher1997](@cite) start with first-order `IMEXEuler()`. In the ARS names, the three digits count implicit solves, explicit evaluations and order, respectively. For `N = 0` all damp infinitely stiff modes to zero except `IMEXARS233()`, whose multiplier tends to `1 − √3`. Check the coupled problem when dispersion and transport act together ([Hunter2024](@cite)). See [imex-rk](@manual) for the coefficients and the coupling conditions of [Kennedy2003](@cite).

```@docs
IMEXMethod
IMEXEuler
IMEXARS222
IMEXARS232
IMEXARS233
IMEXARS343
IMEXARS443
```

## Can I reuse earlier forces?

The multistep formulas of [Ascher1995](@cite) start themselves. Use equal steps without noise or relaxation. For `N = 0` the Crank–Nicolson factor tends to `−1` on very stiff modes. All four backward differentiation formulas damp those modes, but only orders one and two are A-stable ([Hairer1996](@cite)). Resume with `evolve!(u, p, run.restart)` from the unchanged state and equation to keep the history. See [imex-multistep](@manual).

```@docs
IMEXCNAB
IMEXSBDF
```
