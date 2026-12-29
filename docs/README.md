<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Building the WaveTimeSteppers.jl manual and web pages

Both the PDF manual (`manual.pdf`) and the searchable HTML and plain-text web pages are generated from one shared source using `WaterWaveDocs`.

## Requirements

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this repository or export `TOOL` with its absolute path. Follow the tool versions in the `WaterWaveDocs` README (GNU Make, Julia 1.10 or later, Documenter 1.20.0, Pandoc 3.7.0.2 and Typst 0.15.1). Regenerating the CSV tables and SVG figures additionally requires Python 3 with NumPy and Matplotlib, and regenerating the wave-comparison measurements (`make measure`) requires `BENCHMARKS` set to the `WaterWaveBenchmarks` source folder.

## Build and check the book and pages

From the `WaveTimeSteppers` root directory, prepare the test environment (which supplies `FFTW` and `DoubleFloats`) and `WaterWaveDocs`, then build and verify the documentation:

```sh
julia --startup-file=no --project=test -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="${TOOL:-../WaterWaveDocs}" -e 'using Pkg; Pkg.instantiate(; allow_autoprecomp=false)'
make docs
make check
```

## Run tutorials and regenerate measurements

Run all seven progressive tutorials directly in Julia:

```sh
make tutorials
```

Six large curve tables (`breather.csv`, `energy.csv`, `estimate.csv`, `etd_growth.csv`, `gain.csv` and `phases.csv`) are omitted from git and created by `make measure`. From a clean checkout, run `make measure` before `make figures`:

```sh
BENCHMARKS=/path/to/WaterWaveBenchmarks make measure
```

To regenerate the seven tutorial tables, use the following command.

```sh
make tut-measure
```

Run `make figures` with `BENCHMARKS` set as above to reproduce the drawings and animations. The [trajectory program](plots/trajectories.jl) runs the relevant example blocks and writes intermediate tables in `docs/data/frames/`. The [tutorial plots](plots/tutorials.py) use those tables and the measured breather in `docs/data/breather.csv`. Each printed sequence samples the same states as the corresponding animation. The renderer also needs Pillow and uses gifsicle for compression when available.
