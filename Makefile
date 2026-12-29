# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(CURDIR)/test:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index tutorial-phase tutorial-hidden tutorial-longrun tutorial-stochastic-precision tutorial-imex-ssp tutorial-geometric tutorial-lie-highorder equation models choose run estimate formulas imex-ssp geometric lie-group high-order problems reference methods

.NOTPARALLEL:
.PHONY: docs check tutorials measure waves growth others trains forced tut-measure weeks figures
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)

tutorials:
	for f in docs/examples/tut_*.jl; do $(JULIA) --startup-file=no --project=. "$$f" || exit 1; done

measure: waves growth others trains forced tut-measure figures
waves:
	$(JULIA) --startup-file=no -O1 --project=. docs/measure.jl breather orders tables damped regions laws balance estimate gain energy noise phases memory current ratio
growth:
	$(JULIA) --startup-file=no -O1 --project=. docs/measure.jl growth frames cut
others:
	$(JULIA) --startup-file=no -O1 --threads=8 --project=. docs/measure.jl others
trains:
	$(JULIA) --startup-file=no -O2 --threads=8 --project=. docs/measure.jl trains
forced:
	$(JULIA) --startup-file=no -O2 --threads=8 --project=. docs/measure.jl forced
tut-measure:
	$(JULIA) --startup-file=no -O1 --project=. docs/measure.jl tut_phase tut_hidden tut_longrun tut_stochastic_precision tut_imex_ssp tut_geometric tut_lie_highorder
weeks:
	$(JULIA) --startup-file=no -O3 --project=. docs/measure.jl weeks
figures:
	$(JULIA) --startup-file=no -O0 --project=. docs/default.jl >docs/data/default.txt
	$(PYTHON) -B docs/plots/build.py
	$(JULIA) --startup-file=no -O1 --project=. docs/plots/trajectories.jl
	$(PYTHON) -B docs/plots/tutorials.py
