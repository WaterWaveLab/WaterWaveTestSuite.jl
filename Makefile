# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index tutorial-phase tutorial-floor tutorial-operators tutorial-solver-report motion refine practice operators reports models problems reference

.NOTPARALLEL:
.PHONY: docs check measure tutorials figures
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)

tutorials:
	@set -e; for f in docs/examples/tut_*.jl; do \
		echo "$$f"; $(JULIA) --startup-file=no --project=. "$$f"; \
	done

measure:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
	$(MAKE) figures

figures:
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no --project=. docs/plots/tutorials.jl "$(PYTHON)"
