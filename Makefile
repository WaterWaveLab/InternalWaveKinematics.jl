# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(if $(wildcard $(HOME)/workspace/WaterWaveLab/WaterWaveDocs/build.jl),$(abspath $(HOME)/workspace/WaterWaveLab/WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs)))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(abspath docs/tutorial-env):@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-crest-plane tutorial-missing-mode tutorial-stokes-fit tutorial-hos-certification tutorial-directional-2d formulation transfer fast-kinematics certification-1d certification-2d contour acceleration verification reference
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_crest_plane.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_missing_mode.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_stokes_fit.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_hos_certification.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_directional_2d.jl
measure:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(PYTHON) -B docs/plots/tutorials.py
test:
	$(JULIA) --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include(joinpath(pwd(), "test", "runtests.jl"))'
