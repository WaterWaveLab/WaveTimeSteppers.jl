<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Run and resume

The call `run = evolve!(u, problem, T)` advances `u` in place for a duration `T`, starting at zero unless you supply `start_time`. Give `(t₀, t₁)` in place of the duration to set both ends of the clock. Start from a fresh copy of the initial state for each comparison.

The result [`Evolution`](@ref) records `time`, the counts of `accepted` and `rejected` steps, the number of calls to `N` in `evaluations`, the `smallest` and `largest` accepted step lengths, `sample_times`, `samples`, the final `stepper` and the `restart` for continuation. The calls to `N` are the price of a run. Compare two methods by this number at the same final error.

## Accuracy and output

With an error estimate the method can choose the step length using componentwise tolerance scaling and automatic initial step selection ([Hairer1993a](@cite), pp. 167 to 169), together with step holding ([Hairer1996](@cite), p. 124; [Whalen2015](@cite), p. 583) or digital-filter step control ([Gustafsson1988](@cite); [Soderlind2002](@cite); [Soderlind2003](@cite); [Soderlind2006](@cite)). The relative tolerance `rtol` is one number, by default [localTolerance](@number). Set `atol` near zero with one number or one per field. Its default is a hundredth of `rtol` times the initial maximum modulus per field, allowing for motion from the other field of a coupled pair. Supply `atol` if a scale vanishes. See [tolerance](@manual) for the test in each entry. Use `max_step` to resolve fast forcing. Repeat the run with a tolerance ten times smaller and compare the final states. For equal steps, give a positive `step = h` and omit `rtol`, `atol`, `first_step`, `max_step` and `controller`. The library divides the interval into a whole number of equal steps no longer than `h` apart from rounding. With [`Relaxation`](@ref) ([Ketcheson2019](@cite); [Ranocha2020](@cite); [Ranocha2020a](@cite)) these lengths can then increase or decrease slightly to conserve energy. The run still ends at the requested time unless paused.

A damping term proportional to a wave belongs in the linear part. If you leave it in `N`, an exponential method may miss nearly all of the damping. In adaptive runs `ETDRK43()` and `Krogstad43()` can give a [warning about missed damping](estimate.md).

## Long runs

Prefer a tolerance for a long deterministic run. Equal steps can feed a tiny disturbance until the wave breaks up, although the first periods look right (compare the energy-growth analysis of [Ranocha2020b](@cite) and the long-time instability of equal-step exponential schemes in [Lakoba2016](@cite)). The table follows an undisturbed KdV train ([Korteweg1895](@cite), Eq. (20), p. 430) on [trainPoints](@number) points with equal steps of `LawsonRK4()`. It gives the growth rate of a disturbance, predicted and measured, the relative error at time [trainTime](@number) and the time at which the computation breaks down.

[doomed](@table)

With a tolerance the default kept the same train alive for about [weeksPeriods](@number) periods, up to time [weeksTime](@number). Nearly all of its error is an error of position, as the error after the best shift shows (secular phase drift under non-conservative integration is examined in [Hairer2002](@cite), and suppressed here by [`Relaxation`](@ref) following [Ketcheson2019](@cite) and [Ranocha2020](@cite)). The fourth column gives the largest change in the modulus of any harmonic from 6 to [trainLast](@number) after any accepted step.

[weeks](@table)

During such a run watch a conserved quantity and the shortest waves with `observe`. See [slow-growth](@manual) for the growth that remains and what ends it.

This train keeps its shape. When a wave of this kind changes its shape, `LawsonDP54()` with a small tolerance can cost less than the default for the same error after many periods, on a coarse grid. See [what a method charges for](choose.md#What-does-a-method-charge-for-), and [long](@manual) for such a train and for a sea.

## Pause and keep all the samples

This decay has the exact solution `1/(1+t)`. The first program asks for the states at times one and two, pauses after four accepted steps and writes the restart to a file.

[pause](@example)

The restart remembers the samples that are still due. The second program can run in another session. It states the same equation, reads the file and goes on from a copy of the state.

[resume](@example)

Both samples now belong to the second result, and the last value is close to one quarter.

Each result pairs `sample_times` with independent copies in `samples`. The restart keeps the method, step settings and remaining sample times. Omit `saveat` to keep those times. To replace them, give a new list on the original clock. For a forward run from the pause `run` use `saveat = times[times .> run.time]` to avoid repeating a sample at the pause. For a backward run reverse the comparison. Deterministic output may fall inside steps. With random forcing ([Jentzen2009](@cite); weak convergence in [Talay1990](@cite) and [Leimkuhler2015](@cite)) save only at step endpoints.

To monitor both parts, set `watch = (u, t) -> println(t, " ", maximum(abs, u))` and add `observe = watch` to both calls. The observer sees the initial state and every accepted step. The resumed call skips the initial observation so the pause is reported only once. The counts in each result cover that call alone. Give `stop_after` and `max_steps` again if needed.

Use a positive `stop_after` with the original interval to reproduce the adaptive steps of an uninterrupted run. Keeping a shorter interval and later extending it with `until` can change a step at the intermediate endpoint and hence the subsequent steps.

The [`EvolutionRestart`](@ref) holds its own copy of the state. Use `deepcopy(restart.state)` to copy all the fields. Pass the same equation and use `until = 6.0` to extend this run to time six. After changing the state or the equation, begin a fresh run with `(run.time, t₁)`. An equation that carries its parameters in the keyword `model` of [`SemilinearProblem`](@ref) is recognised, and its restart refuses any other.

## A loop of your own

Prepare storage once. This driven mode follows `cos t`. Read the clock with [`current_time`](@ref), especially when relaxation changes the step length.

[loop](@example)

For adaptive steps use `TimeStepper(drive, u)`. The linear decay selects [shortDefault](@number). Pass a trial length to [`adaptive_step!`](@ref) and use the returned `next` for the following trial. Cap it at the time left. The help of [`adaptive_step!`](@ref) shows the whole loop. A relaxed step may be longer than its trial. For relaxation use [`evolve!`](@ref) to land on a prescribed time.

## How much memory does a run keep?

[memory](@table)

The table gives the storage per mode for a diagonal linear part and one `ComplexF64` field, the state itself included. Divide the bytes per mode by 16 to get the number of arrays the size of the state. Each saved state adds one more. The pairs `ETDRK43()` and `Krogstad43()` keep one function of the linear part for the warning even when the steps are equal, `ETDRK54()` allocates its stage and defect arrays once for both equal and adaptive steps, and `ETDRK54FSAL()` drops one array (16 bytes per mode) in equal steps because its restart holds no cached endpoint rate.

To measure this cost, compare `Base.summarysize((u, run))` for [memorySmall](@number) and [memoryLarge](@number) modes after [memorySteps](@number) steps without saved samples. Divide the difference by the number of additional modes. This includes the state, stepper and restart. Temporary work during a step and fixed overhead are excluded.

## Precision and a graphics card

The array sets the precision. Build coefficients and constants at that precision too, and load GenericFFT beside FFTW for transforms in `BigFloat`. The clock has at least double precision. Here both answers approximate one half.

[precision](@example)

For a graphics card (GPU), load the array package for your device and transfer the state once. With CUDA, for instance, call `advance(CUDA.CuArray(Float32[1]))` after `using CUDA`. The broadcast in `advance` operates on the whole array. Use broadcasts or device kernels throughout the rate function, avoid scalar indexing and transfer only the results you need with `Array(u)`. Check against the CPU on a small grid.
