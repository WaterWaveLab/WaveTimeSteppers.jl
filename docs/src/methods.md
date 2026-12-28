<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Methods and controllers

Compare the methods available to `evolve!` and the rules for choosing the next step. See [every method written out](formulas.md) for the formulas.

## Properties and linear functions

```@docs
TimeMethod
phase_ratio
method_order
has_error_estimate
phi
```

## Integrating factors

```@docs
LawsonRK4
LawsonRK43
LawsonBS32
LawsonDP54
LawsonTsit54
LawsonCashKarp54
LawsonVerner
LawsonRungeKutta
LawsonAdamsBashforth
ModifiedLawson
GeneralizedLawson
OptimizedLawson
```

## Exponential methods

```@docs
ETDHeun21
ETDRK4
ETDRK43
DingKang43
Krogstad4
Krogstad43
HochbruckOstermann4
ETDRK54
ETDRK54FSAL
```

## Direct time integration

```@docs
ClassicalRK4
```

## Conservation

```@docs
Relaxation
```

## Step control

Keep the default law first. The others serve a run in which many trials are rejected or the steps vary wildly. In these formulas `hₙ` is the length of the step `n`, `errₙ` its estimated error relative to the tolerances and `p` one more than the lower of the two orders of the pair, which for every pair of the library is the order of the method.

```@docs
SteadyController
PIController
ElementaryController
H211b
H211PI
```
