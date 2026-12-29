<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Find the call and a working example for each part of a time integration.

## Overview

```@docs
WaveTimeSteppers.WaveTimeSteppers
```

## Equation and fields

Every problem takes the semilinear form `du/dt = L u + N(u, t)` of [Hochbruck2010](@cite), Eq. (2.1), p. 213, integrated via integrating factors ([Lawson1967](@cite)) or exponential methods.

```@docs
AbstractTimeProblem
SemilinearProblem
components
NoLinear
DiagonalLinear
PairLinear
WhiteNoise
```

## Complete runs

```@docs
evolve!
Evolution
EvolutionRestart
```

## Individual steps

```@docs
TimeStepper
step!
current_time
adaptive_step!
interpolate!
```
