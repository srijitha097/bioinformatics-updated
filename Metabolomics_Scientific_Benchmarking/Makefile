PYTHON ?= .venv/bin/python
export MPLBACKEND := Agg
export MPLCONFIGDIR := $(CURDIR)/.cache/matplotlib
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1

.PHONY: setup verify smoke lcms test audit
setup:
	python3.11 -m venv .venv
	$(PYTHON) -m pip install -r requirements.txt

verify:
	$(PYTHON) -c 'import sys, numpy, pandas, scipy, matplotlib; print(sys.version); print([(m.__name__,m.__version__) for m in (numpy,pandas,scipy,matplotlib)])'

smoke:
	$(PYTHON) LCMS_Metabolomics_Analysis/scripts/raw.py --smoke

lcms: smoke
	$(PYTHON) LCMS_Metabolomics_Analysis/scripts/raw.py

test:
	@set -e; for project in LCMS_Metabolomics_Analysis Metabolite_Annotation_and_Pathways Stable_Isotope_Tracing Metabolomics_AI_Benchmarks; do $(PYTHON) -m unittest discover -s "$$project/tests" -v; done

audit: verify test
	$(PYTHON) scripts/audit.py

RSCRIPT ?= Rscript
XCMS_RSCRIPT ?=
SPECTRA_PYTHON ?=
.PHONY: peaks annotation isotope benchmark sequential figures download
peaks: lcms
	$(RSCRIPT) --vanilla LCMS_Metabolomics_Analysis/scripts/peaks.R
	$(PYTHON) LCMS_Metabolomics_Analysis/scripts/group.py
	$(RSCRIPT) --vanilla LCMS_Metabolomics_Analysis/scripts/statistics.R

annotation:
	$(PYTHON) Metabolite_Annotation_and_Pathways/scripts/match.py

isotope:
	$(PYTHON) Stable_Isotope_Tracing/scripts/analyze.py

benchmark:
	$(PYTHON) Metabolomics_AI_Benchmarks/scripts/build.py

sequential:
	$(MAKE) peaks
ifneq ($(strip $(XCMS_RSCRIPT)),)
	$(MAKE) xcms RSCRIPT="$(XCMS_RSCRIPT)"
endif
	$(MAKE) human
	$(MAKE) annotation
ifneq ($(strip $(SPECTRA_PYTHON)),)
	$(MAKE) annotation-verify
endif
	$(MAKE) isotope
	$(MAKE) pathway
	$(MAKE) benchmark

figures: sequential

.PHONY: human
human:
	$(PYTHON) LCMS_Metabolomics_Analysis/scripts/human.py

download:
	$(PYTHON) scripts/download.py

.PHONY: human-raw
human-raw:
	$(PYTHON) LCMS_Metabolomics_Analysis/scripts/human.py --raw

.PHONY: xcms-smoke xcms
xcms-smoke:
	$(RSCRIPT) --vanilla LCMS_Metabolomics_Analysis/scripts/xcms.R --smoke

xcms: xcms-smoke
	$(RSCRIPT) --vanilla LCMS_Metabolomics_Analysis/scripts/xcms.R
	$(RSCRIPT) --vanilla LCMS_Metabolomics_Analysis/scripts/xcms_statistics.R

export NUMBA_CACHE_DIR := $(CURDIR)/.cache/numba
.PHONY: annotation-verify
annotation-verify:
	$(or $(SPECTRA_PYTHON),$(PYTHON)) Metabolite_Annotation_and_Pathways/scripts/verify_matches.py

.PHONY: pathway
pathway:
	$(PYTHON) Metabolite_Annotation_and_Pathways/scripts/pathway_context.py
