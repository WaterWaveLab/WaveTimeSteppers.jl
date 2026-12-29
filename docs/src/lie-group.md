<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Lie-group, Magnus and Stiefel-frame methods

A rotation can keep the radius to rounding accuracy and still miss the phase. Choose a method by the information you have about the generator, then halve the step and compare the motion at the same time. See [lie-group](@manual) for a picture of this distinction.

| What you know | Problem | First method to try | Check |
| :-- | :-- | :-- | :-- |
| The generator depends on the state | `LieGroupProblem` | `RKMK4()` | Compare the phase or the spectrum. |
| The generator depends on time or position alone | `LinearNonautonomousProblem` | `Magnus4()` | Test rates that do not commute. |
| Only the directions and their growth matter | `StiefelProblem` | `StiefelRKMK4()` | Check the frame defect and the logarithms separately. |

These are the defaults. Give `evolve!` a fixed `step` in time or length units. Each generator has reciprocal units. Fill every entry of the output with a finite value and leave the state untouched. The methods have no embedded estimate, relaxation or additive noise. Use the optional `model` keyword to identify the equation on restart. The examples below are dimensionless.

## Does the step get the angle right?

A unit angular velocity should turn a vector by two radians in two time units. One Euler step takes it off the circle. One Cayley step turns it by only a quarter turn. With this constant generator the exponential gives the exact rotation up to rounding.

```jldoctest
using WaveTimeSteppers

L = [0.0 -1; 1 0]
y = [1.0, 0.0]
@assert y + 2L*y == [1, 2]
@assert cayley_map(2L)*y ≈ [0, 1]
p = LieGroupProblem((A, y, t) -> (A .= L))
evolve!(y, p, 2.0; method = RKMK4(), step = 0.25)
y ≈ [cos(2.0), sin(2.0)]

# output

true
```

Pass a dimensionless square increment to `matrix_exp` or `cayley_map`. The former scales and squares in the working precision ([Bjorck2015](@cite)). The latter solves with `I − Ω/2`. Reduce the step if the one-norm overflows or the Cayley denominator is singular. The bracket is `AB − BA` and the hat map acts by `ω × v`. The inverse differential `dexpinv(Ω,X,p)` retains bracket powers below `p` with default four. The Cayley inverse differential is an exact quadratic polynomial. See [lie-algebra-maps](@manual) for the proofs and [Iserles2000](@cite) for the sign convention.

```@docs
matrix_exp
cayley_map
commutator
commutator!
dexpinv
dcayinv
hat_so3
vee_so3
```

## Which side does the generator act on?

Pass `generator!(A,Y,t)` to `LieGroupProblem`. Give the integrator a one-based floating-point vector or matrix. The default `:left` advances `Y′ = AY` with the size of `A` set by the rows. For `:right` the equation is `Y′ = YA` and the columns set the size. Use a row matrix for a single row. For `:adjoint` use a square state. The equation `Y′ = AY − YA` advances by similarity, preserving the spectrum in exact arithmetic ([Christiansen2011](@cite)). Here a diagonal matrix turns into its orthogonally similar partner.

```jldoctest
using WaveTimeSteppers

p = LieGroupProblem((A, Y, t) -> (A .= [0 -1; 1 0]); action = :adjoint)
Y = [3.0 0; 0 1]
evolve!(Y, p, π/2; step = π/8)
Y ≈ [1 0; 0 3]

# output

true
```

A custom left action `action(Ω,Y)` must return the action of `exp(Ω)` with the axes of `Y`. Use `retract = :exp` for it. For a quadratic group one may instead choose `:cayley` with a built-in action. A method keyword overrides the problem setting. Check the algebra of your generator yourself. The optional `energy(Y)` only monitors the value. See [rkmk-methods](@manual) for the stage coefficients and the local equation of Munthe-Kaas ([Hairer2002](@cite), [Butcher2016](@cite)).

```@docs
LieGroupMethod
LieGroupProblem
RKMK2
RKMK3
RKMK4
```

## Is the rate independent of the state?

Give `LinearNonautonomousProblem` a function `generator!(A,t)` with the same action conventions. The Magnus rules use one, two or three Gauss samples per step and one exponential. For a smooth field try `Magnus6()`. To avoid commutators use `CommutatorFree4()` with two samples and two exponentials ([Blanes2000](@cite), [Blanes2006](@cite)). Apply the exponential favouring the earlier sample first. See [magnus-methods](@manual) for the weights, the order proof and two misprints in [Blanes2009](@cite).

Try a rotating generator. In rotating coordinates the solution grows as `exp(t)` along the first axis. In the original coordinates its direction turns through one radian by time one. This test checks the order when generators at different times fail to commute.

```jldoctest
using WaveTimeSteppers, LinearAlgebra

function rotating!(A, t)
    s, c = sincos(2t)
    A[1,1], A[1,2] = c, s - 1
    A[2,1], A[2,2] = s + 1, -c
end

function endpoint_error(method, h)
    p = LinearNonautonomousProblem(rotating!)
    y = [1.0, 0.0]
    evolve!(y, p, 1.0; method, step = h)
    return norm(y - exp(1.0) * [cos(1.0), sin(1.0)])
end

methods_to_test = (Magnus2(), Magnus4(), Magnus6(), CommutatorFree4())
errors = map(methods_to_test) do m
    e, f = endpoint_error(m, 1/8), endpoint_error(m, 1/16)
    order = log2(e/f)
    @assert abs(order - method_order(m)) < 0.01
    (e, f, order)
end
map(row -> round(row[3]; digits = 2), errors)

# output

(1.99, 3.99, 5.99, 4.0)
```

```@docs
LinearNonautonomousProblem
Magnus2
Magnus4
Magnus6
CommutatorFree4
```

## How fast does a moving frame grow?

Start with a real `n × k` frame with orthonormal columns. In `StiefelProblem` the function `vector_field!(out,Q,t)` fills the square `n × n` rate for `Y′ = AY` in the default `:qr` mode. Use `mode = :skew` to supply a skew generator directly or `mode = :tangent` for an `n × k` velocity `V` with skew `QᵀV`. Only QR mode accepts `track_R = true`. Supply the frame and a vector of natural logarithms of the diagonal of `R` in the same precision, as in this example of continuous QR ([Bridges2001c](@cite)).

```jldoctest
using WaveTimeSteppers
p = StiefelProblem((A, Q, t) -> (A .= [2 0; 0 -1]); track_R = true)
Q = reshape([1.0, 0.0], 2, 1)
growth = zeros(1)
evolve!((Q, growth), p, 2.0; step = 0.25)
@assert orthogonality_error(Q) == 0
growth ≈ [4.0]

# output

true
```

The column stays fixed while its length grows by `exp(4)`. Divide the change in the logarithm by elapsed time for the finite-time rate. For a Lagrangian frame ([Chardard2011a](@cite), [Chardard2015](@cite)) set `symplectic = true`, use `n = 2k` and require `QᵀJQ = 0` with `J = [0 I; −I 0]`. Supply a Hamiltonian generator in QR or skew mode, or a tangent velocity with symmetric `QᵀJV`. The symplectic frame error is the larger spectral norm of `QᵀQ − I` and `QᵀJQ`.

Choose `StiefelCayley(2)` or `StiefelCayley(4)` for explicit stages in Cayley coordinates. The symmetric `StiefelMidpoint()` is implicit. Its arithmetic mean can lie off the manifold, so extend the field there and shorten the step if the iteration fails. See [stiefel-methods](@manual) for the frame checks and both lifts.

For a two-column check take `Q′ = JQ`. The exponential step follows this rotation exactly up to rounding. Both methods keep the frame constraints even though the midpoint solution misses the angle.

```jldoctest
using WaveTimeSteppers, LinearAlgebra

I₂ = Matrix{Float64}(I, 2, 2)
O = zeros(2, 2)
J = [O I₂; -I₂ O]
Q = [I₂; O]
p = StiefelProblem((V, Q, t) -> mul!(V, J, Q);
                   mode = :tangent, symplectic = true)
exact = [cos(1.0)*I₂; -sin(1.0)*I₂]
X = copy(Q)
evolve!(Q, p, 1.0; step = 1/8)
evolve!(X, p, 1.0; method = StiefelMidpoint(), step = 1/8)
@assert Q ≈ exact
@assert max(symplectic_frame_error(Q), symplectic_frame_error(X)) < 1e-13
0.0072 < norm(X - exact) < 0.0073

# output

true
```

```@docs
StiefelProblem
StiefelMidpoint
StiefelRKMK4
StiefelCayley
orthogonality_error
symplectic_frame_error
```
